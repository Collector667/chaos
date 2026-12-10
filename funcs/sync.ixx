module;

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

#include <Eigen/Dense>

export module sync;

import system;
import RungeKuttaMethods;
import MidPointMethod;
import CDMethod;

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

// Метод интегрирования, которым считается и ведущая, и ведомая системы.
export enum class SyncStepper
{
    RK4,
    MidPoint,
    CD
};

// Результат одного прогона синхронизации.
export struct SyncResult
{
    int rows = 0;
    bool diverged = false;
    double finalError = 0.0;
    double maxError = 0.0;
    double tailError = 0.0;  // СКО ошибки на последней трети окна наблюдения.
    double syncTime = -1.0;  // Первый момент, после которого ||e|| < 0.01*||e(0)||.
    double k = 0.0;
};

namespace sync_detail
{
// Правая часть уравнения ошибки e = s - m при замороженном состоянии
// ведущей системы m:
//   de/dt = f(m + e) - f(m) - mask * k * e.
// Точка e = 0 является точным решением при любом m, поэтому синхронизация
// не ограничена шагом дискретизации (в отличие от интегрирования s напрямую
// с замороженным m, где появляется вынуждающая ошибка порядка O(dt)).
inline State errorRHS(const CaseISystem& sys,
                      const State& m,
                      const std::array<bool, 3>& mask,
                      double k,
                      const State& e)
{
    State d = sys(m + e) - sys(m);
    for (int j = 0; j < 3; ++j)
        if (mask[j])
            d[j] -= k * e[j];
    return d;
}

// Один шаг ведущей системы готовым методом из methods/.
inline State advanceMaster(SyncStepper stepper,
                           const CaseISystem& sys,
                           const State& m,
                           double h)
{
    switch (stepper)
    {
    case SyncStepper::RK4:      return rk4(m, h, sys);
    case SyncStepper::MidPoint: return midPoint(m, h, sys);
    case SyncStepper::CD:       return CD(m, h, sys);
    }
    return m;
}

// Обёртка для CD: метод берёт коэффициенты из sys.coefs и сам строит
// неявный полушаг по z. Для уравнения ошибки связь по z меняет только
// коэффициент при e_z, поэтому c5 заменяется на (c5 - kz). Возникающий
// линейный по e_y член 2*c4*m_y*e_y передаётся в неявный полушаг через
// параметр alpha, а полная правая часть (включая квадратичный e_y^2)
// подаётся через operator().
struct CDErrorSystem
{
    const CaseISystem& sys;
    State m;
    std::array<bool, 3> mask;
    double k;
    std::array<double, 6> coefs;

    CDErrorSystem(const CaseISystem& s,
                  const State& master,
                  const std::array<bool, 3>& mask_,
                  double k_)
        : sys(s), m(master), mask(mask_), k(k_), coefs(s.coefs)
    {
        if (mask[2])
            coefs[5] -= k;
    }

    State operator()(const State& e) const
    {
        return errorRHS(sys, m, mask, k, e);
    }
};

inline State advanceError(SyncStepper stepper,
                          const CaseISystem& sys,
                          const State& m,
                          const std::array<bool, 3>& mask,
                          double k,
                          const State& e,
                          double h)
{
    const auto rhs = [&](const State& p) { return errorRHS(sys, m, mask, k, p); };

    switch (stepper)
    {
    case SyncStepper::RK4:      return rk4(e, h, rhs);
    case SyncStepper::MidPoint: return midPoint(e, h, rhs);
    case SyncStepper::CD:
    {
        const CDErrorSystem wrapped(sys, m, mask, k);
        const double alpha = 2.0 * sys.coefs[4] * m[1];
        return CD(e, h, wrapped, 0.5, alpha, 0.0);
    }
    }
    return e;
}

// Система с диагональной связью на замороженном состоянии партнёра:
//   dp/dt = f(p) + k * mask * (other - p).
inline State coupledRHS(const CaseISystem& sys,
                        const State& other,
                        const std::array<bool, 3>& mask,
                        double k,
                        const State& p)
{
    State d = sys(p);
    for (int j = 0; j < 3; ++j)
        if (mask[j])
            d[j] += k * (other[j] - p[j]);
    return d;
}

// Обёртка для CD в двунаправленной схеме. Связь по z добавляет к уравнению
// член k*(other_z - z): он меняет коэффициент при z (c5 -> c5 - k) и даёт
// постоянное слагаемое k*other_z, которое передаётся в неявный полушаг
// через beta.
struct CDPairSystem
{
    const CaseISystem& sys;
    State other;
    std::array<bool, 3> mask;
    double k;
    std::array<double, 6> coefs;
    double beta = 0.0;

    CDPairSystem(const CaseISystem& s,
                 const State& other_,
                 const std::array<bool, 3>& mask_,
                 double k_)
        : sys(s), other(other_), mask(mask_), k(k_), coefs(s.coefs)
    {
        if (mask[2])
        {
            coefs[5] -= k;
            beta = k * other[2];
        }
    }

    State operator()(const State& p) const
    {
        return coupledRHS(sys, other, mask, k, p);
    }
};

inline State advanceCoupled(SyncStepper stepper,
                            const CaseISystem& sys,
                            const State& p,
                            const State& other,
                            const std::array<bool, 3>& mask,
                            double k,
                            double h)
{
    const auto rhs = [&](const State& q) { return coupledRHS(sys, other, mask, k, q); };

    switch (stepper)
    {
    case SyncStepper::RK4:      return rk4(p, h, rhs);
    case SyncStepper::MidPoint: return midPoint(p, h, rhs);
    case SyncStepper::CD:
    {
        const CDPairSystem wrapped(sys, other, mask, k);
        return CD(p, h, wrapped, 0.5, 0.0, wrapped.beta);
    }
    }
    return p;
}

// Траектория ведущей системы после транзиента: tr[i] соответствует t = i*dt.
inline std::vector<State> masterTrace(SyncStepper stepper,
                                      const CaseISystem& sys,
                                      double dt,
                                      double T_trans,
                                      double T_total)
{
    State m(0.1, 0.0, 0.0);
    const auto nTrans = static_cast<std::size_t>(std::llround(T_trans / dt));
    for (std::size_t i = 0; i < nTrans; ++i)
        m = advanceMaster(stepper, sys, m, dt);

    const auto n = static_cast<std::size_t>(std::llround(T_total / dt)) + 1;
    std::vector<State> tr;
    tr.reserve(n);
    tr.push_back(m);
    for (std::size_t i = 1; i < n; ++i)
    {
        m = advanceMaster(stepper, sys, m, dt);
        tr.push_back(m);
    }
    return tr;
}

// Старший условный показатель Ляпунова поперечной динамики
//   de/dt = (J(m(t)) - diag(k*mask)) e.
// Q обновляется методом RK4, раз в 5 шагов делается QR-нормировка.
inline double maxCLE(const std::vector<State>& tr,
                     std::size_t n,
                     const CaseISystem& sys,
                     double dt,
                     const std::array<bool, 3>& mask,
                     double k)
{
    n = std::min(n, tr.size());
    if (n == 0)
        return 0.0;

    Eigen::Matrix3d Q = Eigen::Matrix3d::Identity();
    Eigen::Vector3d acc = Eigen::Vector3d::Zero();
    int cnt = 0;

    for (std::size_t i = 0; i < n; ++i)
    {
        const State& m = tr[i];

        Eigen::Matrix3d A;
        A << 0.0,                        sys.coefs[0], 0.0,
             sys.coefs[1],               0.0,          sys.coefs[2],
             sys.coefs[3], 2.0 * sys.coefs[4] * m[1],   sys.coefs[5];

        for (int j = 0; j < 3; ++j)
            if (mask[j])
                A(j, j) -= k;

        for (int j = 0; j < 3; ++j)
            Q.col(j) = rk4(State(Q.col(j)), dt,
                           [&](const State& v) { return State(A * v); });

        if (++cnt == 5)
        {
            cnt = 0;
            Eigen::HouseholderQR<Eigen::Matrix3d> qr(Q);
            Q = qr.householderQ() * Eigen::Matrix3d::Identity();
            const Eigen::Matrix3d R = qr.matrixQR().triangularView<Eigen::Upper>();
            for (int j = 0; j < 3; ++j)
                acc[j] += std::log(std::abs(R(j, j)));
        }
    }

    const double T = static_cast<double>(n) * dt;
    return (T > 0.0) ? acc[0] / T : 0.0;
}

inline void writeRow(std::ofstream& file, double t, const State& m, const State& s,
                     const State& e, int diverged)
{
    file << t
         << ',' << m[0] << ',' << m[1] << ',' << m[2]
         << ',' << s[0] << ',' << s[1] << ',' << s[2]
         << ',' << e[0] << ',' << e[1] << ',' << e[2]
         << ',' << e.norm()
         << ',' << diverged << '\n';
}

struct SimStats
{
    int rows = 0;
    bool diverged = false;
    double finalError = 0.0;
    double maxError = 0.0;
    double tailError = 0.0;
    double syncTime = -1.0;
};

// Интегрирование ведомой системы вдоль готовой траектории ведущей.
// onRow(t, master, slave, error, diverged) вызывается на каждой записываемой точке.
template <class RowFn>
SimStats simulateSlave(SyncStepper stepper,
                       const CaseISystem& sys,
                       const State& slave0,
                       const std::vector<State>& trace,
                       double dt,
                       double T_obs,
                       const std::array<bool, 3>& mask,
                       double k,
                       RowFn&& onRow)
{
    SimStats r;

    State master = trace.front();
    State error = slave0 - master;

    const auto n = std::min(trace.size() - 1,
                            static_cast<std::size_t>(std::llround(T_obs / dt)));

    const double e0 = error.norm();
    const double threshold = 0.01 * e0;

    r.finalError = e0;
    r.maxError = e0;

    double syncStart = (e0 < threshold) ? 0.0 : -1.0;
    double tailSum = 0.0;
    std::size_t tailCount = 0;
    const std::size_t tailFrom = (2 * n) / 3;

    onRow(0.0, master, master + error, error, 0);
    ++r.rows;

    for (std::size_t i = 0; i < n; ++i)
    {
        const State mPrev = trace[i];
        const State mNext = trace[i + 1];

        error = advanceError(stepper, sys, mPrev, mask, k, error, dt);
        master = mNext;
        const State slave = master + error;

        const double err = error.norm();
        r.finalError = err;
        if (err > r.maxError)
            r.maxError = err;

        if (i >= tailFrom)
        {
            tailSum += err * err;
            ++tailCount;
        }

        const double t = static_cast<double>(i + 1) * dt;
        if (err < threshold)
        {
            if (syncStart < 0.0)
                syncStart = t;
        }
        else
        {
            syncStart = -1.0;
        }

        if (isDiverged(master) || isDiverged(slave))
        {
            r.diverged = true;
            onRow(t, master, slave, error, 1);
            ++r.rows;
            break;
        }

        onRow(t, master, slave, error, 0);
        ++r.rows;
    }

    r.tailError = (tailCount > 0) ? std::sqrt(tailSum / static_cast<double>(tailCount))
                                  : r.finalError;
    r.syncTime = (r.finalError < threshold) ? syncStart : -1.0;
    return r;
}

// Двунаправленное интегрирование пары систем:
//   dm/dt = f(m) + mask * k * (s - m),
//   ds/dt = f(s) + mask * k * (m - s).
// Связь берётся с начала шага (состояние партнёра заморожено). При m = s
// обе системы делают одинаковый шаг, поэтому e = 0 сохраняется точно.
template <class RowFn>
SimStats simulatePair(SyncStepper stepper,
                      const CaseISystem& sys,
                      const State& m0,
                      const State& s0,
                      double dt,
                      double T_obs,
                      const std::array<bool, 3>& mask,
                      double k,
                      RowFn&& onRow)
{
    SimStats r;

    State m = m0;
    State s = s0;
    State error = s - m;

    const auto n = static_cast<std::size_t>(std::llround(T_obs / dt));

    const double e0 = error.norm();
    const double threshold = 0.01 * e0;

    r.finalError = e0;
    r.maxError = e0;

    double syncStart = (e0 < threshold) ? 0.0 : -1.0;
    double tailSum = 0.0;
    std::size_t tailCount = 0;
    const std::size_t tailFrom = (2 * n) / 3;

    onRow(0.0, m, s, error, 0);
    ++r.rows;

    for (std::size_t i = 0; i < n; ++i)
    {
        const State mPrev = m;
        const State sPrev = s;

        m = advanceCoupled(stepper, sys, mPrev, sPrev, mask, k, dt);
        s = advanceCoupled(stepper, sys, sPrev, mPrev, mask, k, dt);
        error = s - m;

        const double err = error.norm();
        r.finalError = err;
        if (err > r.maxError)
            r.maxError = err;

        if (i >= tailFrom)
        {
            tailSum += err * err;
            ++tailCount;
        }

        const double t = static_cast<double>(i + 1) * dt;
        if (err < threshold)
        {
            if (syncStart < 0.0)
                syncStart = t;
        }
        else
        {
            syncStart = -1.0;
        }

        if (isDiverged(m) || isDiverged(s))
        {
            r.diverged = true;
            onRow(t, m, s, error, 1);
            ++r.rows;
            break;
        }

        onRow(t, m, s, error, 0);
        ++r.rows;
    }

    r.tailError = (tailCount > 0) ? std::sqrt(tailSum / static_cast<double>(tailCount))
                                  : r.finalError;
    r.syncTime = (r.finalError < threshold) ? syncStart : -1.0;
    return r;
}
} // namespace sync_detail

// Метод Пекоры–Кэрролла с диагональной связью.
//
//   ds/dt = f(s) + mask * k * (m - s)
//
// Ведущая система интегрируется автономно, ведомая — тем же методом с
// добавкой связи. slave0 — начальное состояние ведомой системы.
export SyncResult buildPecoraCarroll(const CaseISystem& sys,
                                     double dt,
                                     double T_trans,
                                     double T_obs,
                                     const std::array<bool, 3>& mask,
                                     double k,
                                     const State& slave0,
                                     const std::string& filename,
                                     SyncStepper stepper)
{
    SyncResult result;

    if (dt <= 0.0 || T_obs <= 0.0)
        return result;

    const auto trace = sync_detail::masterTrace(stepper, sys, dt, T_trans, T_obs);

    std::filesystem::path dir = std::filesystem::path(PROJECT_ROOT_DIR) / "csv" / "lab5";
    if (!std::filesystem::exists(dir))
        std::filesystem::create_directories(dir);

    std::ofstream file(dir / filename, std::ios::out | std::ios::trunc);
    if (!file.is_open())
        return result;

    file << "time,xm,ym,zm,xs,ys,zs,ex,ey,ez,err,diverged\n";
    file << std::setprecision(12);

    const auto stats = sync_detail::simulateSlave(
        stepper, sys, slave0, trace, dt, T_obs, mask, k,
        [&](double t, const State& m, const State& s, const State& e, int diverged) {
            sync_detail::writeRow(file, t, m, s, e, diverged);
        });

    result.rows = stats.rows;
    result.diverged = stats.diverged;
    result.finalError = stats.finalError;
    result.maxError = stats.maxError;
    result.tailError = stats.tailError;
    result.syncTime = stats.syncTime;
    result.k = k;
    return result;
}

// Старший условный показатель Ляпунова для выбранной маски и коэффициента k.
export double pecoraCarrollCLE(const CaseISystem& sys,
                               double dt,
                               double T_trans,
                               double T_cle,
                               const std::array<bool, 3>& mask,
                               double k,
                               SyncStepper stepper)
{
    const auto trace = sync_detail::masterTrace(stepper, sys, dt, T_trans, T_cle);
    return sync_detail::maxCLE(trace, trace.size(), sys, dt, mask, k);
}

// Автоподбор k.
//
// Сканируется сетка [kMin, kMax]. Кандидат принимается, только если
// старший условный показатель Ляпунова отрицателен с запасом (CLE < -1e-3),
// иначе режим не синхронизируется асимптотически. Среди устойчивых k
// выбирается режим с минимальной хвостовой ошибкой; если несколько k дают
// ошибку на уровне машинной точности, выбирается k с самым отрицательным CLE
// (максимальная скорость синхронизации).
// Возвращает -1, если ни один k не даёт CLE < -1e-3.
export double autotunePecoraCarroll(const CaseISystem& sys,
                                    double dt,
                                    double T_trans,
                                    double T_obs,
                                    const std::array<bool, 3>& mask,
                                    const State& slave0,
                                    SyncStepper stepper,
                                    double kMin = 0.05,
                                    double kMax = 2.0,
                                    int nK = 40,
                                    double cleWindow = 1000.0)
{
    if (nK < 1 || dt <= 0.0 || T_obs <= 0.0)
        return -1.0;

    const double tTotal = std::max(T_obs, cleWindow);
    const auto trace = sync_detail::masterTrace(stepper, sys, dt, T_trans, tTotal);
    const auto nCle = std::min(
        trace.size(),
        static_cast<std::size_t>(std::llround(cleWindow / dt)) + 1);

    double bestK = -1.0;
    double bestTail = std::numeric_limits<double>::infinity();
    double bestCle = std::numeric_limits<double>::infinity();

    for (int i = 0; i < nK; ++i)
    {
        const double k = (nK == 1)
            ? kMin
            : kMin + (kMax - kMin) * static_cast<double>(i) / (nK - 1);

        const double cle = sync_detail::maxCLE(trace, nCle, sys, dt, mask, k);
        if (!(cle < -1e-3))
            continue;

        const auto stats = sync_detail::simulateSlave(
            stepper, sys, slave0, trace, dt, T_obs, mask, k,
            [](double, const State&, const State&, const State&, int) {});

        if (stats.diverged)
            continue;

        // Всё, что ниже 1e-12, считаем «машинным нулём»: иначе выбор k
        // определяется шумом округления.
        const double score = std::max(stats.tailError, 1e-12);

        if (score < bestTail || (score <= bestTail && cle < bestCle))
        {
            bestTail = score;
            bestCle = cle;
            bestK = k;
        }
    }

    return bestK;
}

// =====================================================================
// Двунаправленная (взаимная) синхронизация.
//
//   dm/dt = f(m) + mask * k * (s - m)
//   ds/dt = f(s) + mask * k * (m - s)
//
// Для ошибки e = s - m:
//   de/dt = f(m+e) - f(m) - 2 * mask * k * e,
// то есть поперечная связь вдвое сильнее, чем в схеме Пекоры–Кэрролла.
// Поэтому CLE считается для J(m) - diag(2*k*mask).
// =====================================================================

export SyncResult buildBidirectional(const CaseISystem& sys,
                                     double dt,
                                     double T_obs,
                                     const std::array<bool, 3>& mask,
                                     double k,
                                     const State& m0,
                                     const State& s0,
                                     const std::string& filename,
                                     SyncStepper stepper)
{
    SyncResult result;

    if (dt <= 0.0 || T_obs <= 0.0)
        return result;

    std::filesystem::path dir = std::filesystem::path(PROJECT_ROOT_DIR) / "csv" / "lab5";
    if (!std::filesystem::exists(dir))
        std::filesystem::create_directories(dir);

    std::ofstream file(dir / filename, std::ios::out | std::ios::trunc);
    if (!file.is_open())
        return result;

    file << "time,xm,ym,zm,xs,ys,zs,ex,ey,ez,err,diverged\n";
    file << std::setprecision(12);

    const auto stats = sync_detail::simulatePair(
        stepper, sys, m0, s0, dt, T_obs, mask, k,
        [&](double t, const State& m, const State& s, const State& e, int diverged) {
            sync_detail::writeRow(file, t, m, s, e, diverged);
        });

    result.rows = stats.rows;
    result.diverged = stats.diverged;
    result.finalError = stats.finalError;
    result.maxError = stats.maxError;
    result.tailError = stats.tailError;
    result.syncTime = stats.syncTime;
    result.k = k;
    return result;
}

// Старший условный показатель Ляпунова поперечной динамики при
// двунаправленной связи (учитывается множитель 2).
export double bidirectionalCLE(const CaseISystem& sys,
                               double dt,
                               double T_trans,
                               double T_cle,
                               const std::array<bool, 3>& mask,
                               double k,
                               SyncStepper stepper)
{
    const auto trace = sync_detail::masterTrace(stepper, sys, dt, T_trans, T_cle);
    return sync_detail::maxCLE(trace, trace.size(), sys, dt, mask, 2.0 * k);
}

// Автоподбор k для двунаправленной связи. Сетка по k задана так, чтобы
// эффективная поперечная связь 2*k не превышала диапазон, использованный
// для Пекоры–Кэрролла (0.05..2.0): kMin=0.025, kMax=1.0.
// Критерий тот же: CLE < -1e-3, затем минимум хвостовой ошибки.
export double autotuneBidirectional(const CaseISystem& sys,
                                    double dt,
                                    double T_trans,
                                    double T_obs,
                                    const std::array<bool, 3>& mask,
                                    const State& m0,
                                    const State& s0,
                                    SyncStepper stepper,
                                    double kMin = 0.025,
                                    double kMax = 1.0,
                                    int nK = 40,
                                    double cleWindow = 1000.0)
{
    if (nK < 1 || dt <= 0.0 || T_obs <= 0.0)
        return -1.0;

    const double tTotal = std::max(T_obs, cleWindow);
    const auto trace = sync_detail::masterTrace(stepper, sys, dt, T_trans, tTotal);
    const auto nCle = std::min(
        trace.size(),
        static_cast<std::size_t>(std::llround(cleWindow / dt)) + 1);

    double bestK = -1.0;
    double bestTail = std::numeric_limits<double>::infinity();
    double bestCle = std::numeric_limits<double>::infinity();

    for (int i = 0; i < nK; ++i)
    {
        const double k = (nK == 1)
            ? kMin
            : kMin + (kMax - kMin) * static_cast<double>(i) / (nK - 1);

        const double cle = sync_detail::maxCLE(trace, nCle, sys, dt, mask, 2.0 * k);
        if (!(cle < -1e-3))
            continue;

        const auto stats = sync_detail::simulatePair(
            stepper, sys, m0, s0, dt, T_obs, mask, k,
            [](double, const State&, const State&, const State&, int) {});

        if (stats.diverged)
            continue;

        const double score = std::max(stats.tailError, 1e-12);

        if (score < bestTail || (score <= bestTail && cle < bestCle))
        {
            bestTail = score;
            bestCle = cle;
            bestK = k;
        }
    }

    return bestK;
}
