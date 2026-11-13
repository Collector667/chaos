#include <fstream>
#include <filesystem>
#include <iostream>
#include <vector>
#include <array>
#include <string>
#include "raylib.h"
#include "rcamera.h"
#include <Eigen/Dense>

import CDMethod;
import EulerCramerMethod;
import EulerMethod;
import MidPointMethod;
import RungeKuttaMethods;
import csv;
import chaosRisuyka;
import bifurcation;
import lyapunov;
import volume;
import system;


// =====================================================================
// ПРИМЕР ИСПОЛЬЗОВАНИЯ В MAIN (Генерация двух систем)
// =====================================================================
State lorenz(const State& s)
{

    State ds;
    ds[0] = 10.0 * (s[1] - s[0]);
    ds[1] = s[0] * (28.0 - s[2]) - s[1];
    ds[2] = s[0] * s[1] - (8.0 / 3.0) * s[2];
    return ds;
}


// =====================================================================
// Лабораторная работа №4, пункт 1: фазовый объём V(a).
// Считает три набора данных — midPoint, rk4, CD.
// =====================================================================
int runLab4Volume()
{
    const std::array<double, 6> coefs_base{-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    const double a_min = -0.5;
    const double a_max = -0.15;
    const std::size_t Na = 200;

    const double dt = 0.01;
    const double T_trans = 4000.0;
    const double T_meas = 4000.0;

    auto runMethod = [&](const char* method, auto integrator) -> int
    {
        const std::string file = std::string("volume_a_") + method + ".csv";

        const int rows = buildVolumeA(coefs_base, a_min, a_max, Na, dt,
                                      T_trans, T_meas, file, integrator);

        if (rows < 0)
        {
            std::cerr << "Ошибка расчёта фазового объёма (" << method << ")!\n";
            return -1;
        }

        std::cout << "volume_a " << method << ": " << rows << " rows\n";
        return rows;
    };

    if (runMethod("midPoint", midPoint) < 0) return 1;
    if (runMethod("rk4", rk4) < 0) return 1;
    if (runMethod("CD", CD) < 0) return 1;

    std::cout << "VOLUME DONE\n";
    return 0;
}


// =====================================================================
// Лабораторная работа №4, пункт 2: фазовый объём V(dt).
// Считает три набора данных — midPoint, rk4, CD.
// =====================================================================
int runLab4VolumeDt()
{
    const std::array<double, 6> coefs_base{-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    const double dt_min = 0.01;
    const double dt_max = 1.0;
    const std::size_t Ndt = 100;

    const double T_trans = 4000.0;
    const double T_meas = 4000.0;

    auto runMethod = [&](const char* method, auto integrator) -> int
    {
        const std::string file = std::string("volume_dt_") + method + ".csv";

        const int rows = buildVolumeDt(coefs_base, dt_min, dt_max, Ndt,
                                       T_trans, T_meas, file, integrator);

        if (rows < 0)
        {
            std::cerr << "Ошибка расчёта V(dt) (" << method << ")!\n";
            return -1;
        }

        std::cout << "volume_dt " << method << ": " << rows << " rows\n";
        return rows;
    };

    if (runMethod("midPoint", midPoint) < 0) return 1;
    if (runMethod("rk4", rk4) < 0) return 1;
    if (runMethod("CD", CD) < 0) return 1;

    std::cout << "VOLUME DT DONE\n";
    return 0;
}


int main(int argc, char** argv)
{
    if (argc > 1 && std::string(argv[1]) == "lab4")
    {
        if (argc > 2 && std::string(argv[2]) == "dt")
            return runLab4VolumeDt();
        return runLab4Volume();
    }

    // ===================== 3D-ВИЗУАЛИЗАЦИЯ =====================
    AppConfig CFG;
    //    CFG.offsetZ = -25.0f; // Центруем аттрактор по высоте

    int totalSteps = 200000;
    double dt = 0.01;

    // Система Case I с коэффициентами (нужна методам, которым требуются параметры, напр. CD)
    const CaseISystem sys_caseI{};

    //// ============ СТАРШИЙ ПОКАЗАТЕЛЬ ЛЯПУНОВА ПО a ============
    //{
    //    std::array<double, 6> coefs_base = {-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    //    auto runLyapA = [&](const char* method, const char* file, auto integrator) -> bool
    //    {
    //        const int nl = buildLyapunovA(
    //            coefs_base,
    //            -0.5, -0.15, 400,   // a_min, a_max, Na
    //            0.01,               // dt
    //            4000.0,             // T_trans (сходимость к аттрактору медленная)
    //            2000.0,             // T_meas (N = 200 000 шагов)
    //            1e-8,               // d0
    //            file,
    //            integrator
    //        );

    //        if (nl < 0)
    //        {
    //            std::cerr << "Ошибка расчёта показателя Ляпунова (" << method << ")!\n";
    //            return false;
    //        }
    //        std::cout << "Lyapunov a " << method << ": " << nl << " rows\n";
    //        return true;
    //    };

    //    if (!runLyapA("rk4", "lyapunov_a_rk4.csv", rk4)) return 1;
    //    if (!runLyapA("midPoint", "lyapunov_a_midPoint.csv", midPoint)) return 1;
    //    if (!runLyapA("CD", "lyapunov_a_CD.csv", CD)) return 1;
    //}

    //// ============ СТАРШИЙ ПОКАЗАТЕЛЬ ЛЯПУНОВА ПО (a, b) ============
    //{
    //    std::array<double, 6> coefs_base = {-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    //    auto runLyapAB = [&](const char* method, const char* file, auto integrator) -> bool
    //    {
    //        const int n = buildLyapunov2D(
    //            coefs_base,
    //            0, -0.5, -0.15, 100,   // p1: a = coefs[0]
    //            1,  0.5,  1.3,  100,   // p2: b = coefs[1]
    //            0.01, 4000.0, 2000.0, 1e-8,
    //            file,
    //            integrator
    //        );

    //        if (n < 0)
    //        {
    //            std::cerr << "Ошибка расчёта Ляпунова (a,b), " << method << "!\n";
    //            return false;
    //        }
    //        std::cout << "Lyapunov ab " << method << ": " << n << " rows\n";
    //        return true;
    //    };

    //    if (!runLyapAB("rk4", "lyapunov_2D_ab_rk4.csv", rk4)) return 1;
    //    if (!runLyapAB("midPoint", "lyapunov_2D_ab_midPoint.csv", midPoint)) return 1;
    //    if (!runLyapAB("CD", "lyapunov_2D_ab_CD.csv", CD)) return 1;
    //}

    //// ============ СТАРШИЙ ПОКАЗАТЕЛЬ ЛЯПУНОВА ПО (a, dt) ============
    //{
    //    std::array<double, 6> coefs_base = {-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    //    auto runLyapAdt = [&](const char* method, const char* file, auto integrator) -> bool
    //    {
    //        const int n = buildLyapunovA_dt(
    //            coefs_base,
    //            -0.5, -0.15, 100,   // a = coefs[0]
    //            0.01, 1.0, 100,     // dt
    //            4000.0, 2000.0,     // T_trans, T_meas (единицы времени)
    //            1e-8,               // d0
    //            file,
    //            integrator
    //        );

    //        if (n < 0)
    //        {
    //            std::cerr << "Ошибка расчёта Ляпунова (a,dt), " << method << "!\n";
    //            return false;
    //        }
    //        std::cout << "Lyapunov adt " << method << ": " << n << " rows\n";
    //        return true;
    //    };

    //    if (!runLyapAdt("rk4", "lyapunov_dt_rk4.csv", rk4)) return 1;
    //    if (!runLyapAdt("midPoint", "lyapunov_dt_midPoint.csv", midPoint)) return 1;
    //    if (!runLyapAdt("CD", "lyapunov_dt_CD.csv", CD)) return 1;
    //}

    //std::cout << "LYAPUNOV DONE" << std::endl;

    // Векторы для хранения всех наших графиков
    std::vector<std::vector<Vector3>> allTrajectories;
    std::vector<std::vector<Color>> allColors;

    // --- ГРАФИК 1 (Красный градиент, старт из 1.0, 1.0, 1.0) ---
    State state1(0.1, 0.0, 0.0);
    std::vector<Vector3> traj1;
    std::vector<Color> col1;

    // --- ГРАФИК 2 (Синий градиент, старт сдвинут всего на 0.001) ---
    State state2(0.1, 0.0, 0.0);
    std::vector<Vector3> traj2;
    std::vector<Color> col2;

    State state3(0.1, 0.0, 0.0);
    std::vector<Vector3> traj3;
    std::vector<Color> col3;

    State state4(0.1, 0.0, 0.0);
    std::vector<Vector3> traj4;
    std::vector<Color> col4;

    State state5(0.1, 0.0, 0.0);
    std::vector<Vector3> traj5;
    std::vector<Color> col5;
    for (int i = 0; i < totalSteps; ++i)
    {
        // Точки первой системы
        traj1.push_back(Vector3{(float)state1[0], (float)(state1[2]), (float)state1[1]});
        float t1 = (float)i / totalSteps;
        col1.push_back(Color{255, 0, 0, 255}); // От черного к красному
        state1 = euler(state1, dt, sys_caseI);

        // Точки второй системы
        traj2.push_back(Vector3{(float)state2[0], (float)(state2[2]), (float)state2[1]});
        float t2 = (float)i / totalSteps;
        col2.push_back(Color{0, 200, 255, 255}); // От черного к голубому
        state2 = midPoint(state2, dt, sys_caseI);

        // Точки второй системы
        traj3.push_back(
            Vector3{(float)state3[0], (float)(state3[2] + CFG.offsetZ), (float)state3[1]});
        float t3 = (float)i / totalSteps;
        col3.push_back(Color{0, 255, 0, 255}); // От черного к голубому
        state3 = eulerCramer(state3, dt, sys_caseI);

        // Точки второй системы
        traj4.push_back(
            Vector3{(float)state4[0], (float)(state4[2] + CFG.offsetZ), (float)state4[1]});
        float t4 = (float)i / totalSteps;
        col4.push_back(Color{0, 120, 0, 255}); // От черного к голубому
        state4 = rk4(state4, dt, sys_caseI);

        traj5.push_back(
            Vector3{(float)state5[0], (float)(state5[2] + CFG.offsetZ), (float)state5[1]});
        float t5 = (float)i / totalSteps;
        col5.push_back(Color{0, 120, 0, 255}); // От черного к голубому
        state5 = CD(state5, dt, sys_caseI);
    }
    // Запихиваем оба графика в главный вектор
    //
    allTrajectories.push_back(traj1);
    allTrajectories.push_back(traj2);
    allTrajectories.push_back(traj3);
    allTrajectories.push_back(traj4);
    allTrajectories.push_back(traj5);
    ////
    ////
    ////
    allColors.push_back(col1);
    allColors.push_back(col2);
    allColors.push_back(col3);
    allColors.push_back(col4);
    allColors.push_back(col5);

    writeTrajectoryCSV(traj1, dt, "Euler", 1);
    writeTrajectoryCSV(traj2, dt, "midPoint", 1);
    writeTrajectoryCSV(traj3, dt, "EulerCramer", 1);
    writeTrajectoryCSV(traj4, dt, "rk4", 1);
    writeTrajectoryCSV(traj5, dt, "CD", 1);

    // Вызываем визуализатор для ВСЕХ графиков сразу!
    VisualizeSystem(allTrajectories, allColors, CFG);

    //std::cout << "bif 1d" << "\n";

    //// ===================== БИФУРКАЦИОННАЯ ДИАГРАММА ПО a =====================
    //{
    //     //Коэффициенты Sprott Case I (как у CaseI в main.cpp)
    //    std::array<double, 6> coefs_base = {-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    //    std::cout << "bif 1d rk4" << "\n";

    //    int n1 = buildBifurcationA(
    //        coefs_base,
    //        -0.5,    // a_min
    //        -0.15,   // a_max (система расходится при a > -0.14)
    //        900,     // Na
    //        0.01,    // dt
    //        900.0,   // T_trans
    //        1400.0,  // T_steady
    //        "bifurcation_a_rk4.csv",
    //        rk4
    //    );
    //    std::cout << "bif 1d mp" << "\n";

    //    int n2 = buildBifurcationA(
    //        coefs_base,
    //        -0.5,
    //        -0.15,
    //        900,
    //        0.01,
    //        900.0,
    //        1400.0,
    //        "bifurcation_a_midPoint.csv",
    //        midPoint
    //    );

    //    std::cout << "bif 1d cd" << "\n";

    //    int n3 = buildBifurcationA(
    //        coefs_base,
    //        -0.5,
    //        -0.15,
    //        900,
    //        0.01,
    //        900.0,
    //        1400.0,
    //        "bifurcation_a_CD.csv",
    //        CD
    //    );

    //    if (n1 < 0 || n2 < 0 || n3 < 0)
    //    {
    //        std::cerr << "Ошибка построения бифуркационной диаграммы!\n";
    //        return 1;
    //    }
    //    std::cout << "Bifurcation rk4:      " << n1 << " rows\n";
    //    std::cout << "Bifurcation midPoint: " << n2 << " rows\n";
    //    std::cout << "Bifurcation CD:       " << n3 << " rows\n";
    //}

    //std::cout << "bif 2d" << "\n";

    //// ============ БИФУРКАЦИОННАЯ ДИАГРАММА ПО ДВУМ ПАРАМЕТРАМ (a, b) ============
    //{
    //    std::array<double, 6> coefs_base = {-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    //    std::cout << "bif 2d rk4" << "\n";

    //    int n1 = buildBifurcation2D(
    //        coefs_base,
    //        0, -0.5, -0.15, 100,   // p1: a = coefs[0]
    //        1,  0.5,  1.3,  100,   // p2: b = coefs[1]
    //        0.01, 500.0, 800.0,    // dt, T_trans, T_steady
    //        0.02,                  // delta (точность уникальных максимумов)
    //        "bifurcation_2D_ab_rk4.csv",
    //        rk4
    //    );

    //    std::cout << "bif 2d mp" << "\n";

    //    int n2 = buildBifurcation2D(
    //        coefs_base,
    //        0, -0.5, -0.15, 100,
    //        1,  0.5,  1.3,  100,
    //        0.01, 500.0, 800.0,
    //        0.02,
    //        "bifurcation_2D_ab_midPoint.csv",
    //        midPoint
    //    );

    //    std::cout << "bif 2d cd" << "\n";

    //    int n3 = buildBifurcation2D(
    //        coefs_base,
    //        0, -0.5, -0.15, 100,
    //        1,  0.5,  1.3,  100,
    //        0.01, 500.0, 800.0,
    //        0.02,
    //        "bifurcation_2D_ab_CD.csv",
    //        CD
    //    );

    //    if (n1 < 0 || n2 < 0 || n3 < 0)
    //    {
    //        std::cerr << "Ошибка построения 2D (a,b) диаграммы!\n";
    //        return 1;
    //    }
    //    std::cout << "Bifurcation2D(a,b) rk4:      " << n1 << " rows\n";
    //    std::cout << "Bifurcation2D(a,b) midPoint: " << n2 << " rows\n";
    //    std::cout << "Bifurcation2D(a,b) CD:       " << n3 << " rows\n";
    //}

    //// ============ БИФУРКАЦИОННАЯ ДИАГРАММА ОТ a И ШАГА dt ============
    //{
    //    std::array<double, 6> coefs_base = {-0.2, 1.0, 1.0, 1.0, 1.0, -1.0};

    //    int n1 = buildBifurcationA_dt(
    //        coefs_base,
    //        -0.5, -0.15, 100,   // a = coefs[0]
    //         0.01, 1.0, 100,    // dt
    //        500.0, 800.0,       // T_trans, T_steady (единицы времени)
    //        0.02,               // delta (точность уникальных максимумов)
    //        "bifurcation_dt_rk4.csv",
    //        rk4
    //    );

    //    int n2 = buildBifurcationA_dt(
    //        coefs_base,
    //        -0.5, -0.15, 100,
    //         0.01, 1.0, 100,
    //        500.0, 800.0,
    //        0.02,
    //        "bifurcation_dt_midPoint.csv",
    //        midPoint
    //    );

    //    int n3 = buildBifurcationA_dt(
    //        coefs_base,
    //        -0.5, -0.15, 100,
    //         0.01, 1.0, 100,
    //        500.0, 800.0,
    //        0.02,
    //        "bifurcation_dt_CD.csv",
    //        CD
    //    );

    //    if (n1 < 0 || n2 < 0 || n3 < 0)
    //    {
    //        std::cerr << "Ошибка построения бифуркационной диаграммы от a и dt!\n";
    //        return 1;
    //    }
    //    std::cout << "BifurcationDT rk4:      " << n1 << " rows\n";
    //    std::cout << "BifurcationDT midPoint: " << n2 << " rows\n";
    //    std::cout << "BifurcationDT CD:       " << n3 << " rows\n";
    //}

    return 0;
}
