module;

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <Eigen/Dense>

export module volume;

import system;

// Результат расчёта фазового объёма.
// volume — объём фазового пространства, занятый аттрактором.
export struct VolumeResult
{
    double volume;
    bool diverged = false;
};

// Оценка фазового объёма по размаху координат.
//
// После транзиента на протяжении steps_m шагов для x, y, z независимо
// ищутся глобальные максимум и минимум, затем
//
//     V = (max_x - min_x) * (max_y - min_y) * (max_z - min_z).
//
// steps_t — длина транзиента в шагах,
// steps_m — длина участка измерения в шагах.
export VolumeResult volumeNode(const auto& integrator, const CaseISystem& sys, double dt,
                               std::size_t steps_t, std::size_t steps_m)
{
    VolumeResult r;

    State s{0.1, 0.0, 0.0};

    // 1) Транзиент: выводим траекторию на аттрактор.
    for (std::size_t i = 0; i < steps_t; ++i)
    {
        s = integrator(s, dt, sys);
        if (isDiverged(s)) { r.diverged = true; return r; }
    }

    s = integrator(s, dt, sys);
    if (isDiverged(s)) { r.diverged = true; return r; }


    double maxX = s[0], maxY = s[1], maxZ = s[2];
    double minX = s[0], minY = s[1], minZ = s[2];

    for (std::size_t i = 1; i < steps_m; ++i)
    {
        s = integrator(s, dt, sys);
        if (isDiverged(s)) { r.diverged = true; return r; }

        if (s[0] > maxX) maxX = s[0];
        else if (s[0] < minX) minX = s[0];

        if (s[1] > maxY) maxY = s[1];
        else if (s[1] < minY)
            minY = s[1];

        if (s[2] > maxZ) maxZ = s[2];
        else if (s[2] < minZ)
            minZ = s[2];
    }

    r.volume = (maxX - minX) * (maxY - minY) * (maxZ - minZ);

    return r;
}

// Строит зависимость фазового объёма от параметра a = coefs[0].
//
// T_meas — длительность участка измерения: в volumeNode передаётся
// steps_m = steps(T_meas), и объём считается по размаху координат
// на всём этом участке.
//
// CSV: p1,vol,diverged. На каждое a пишется одна строка.
export int buildVolumeA(const std::array<double, 6>& coefs_base,
                        double a_min, double a_max, std::size_t Na,
                        double dt, double T_trans, double T_meas,
                        const std::string& filename, auto integrator)
{
    std::filesystem::path csv_dir = std::filesystem::current_path() / "csv";
    if (!std::filesystem::exists(csv_dir))
        std::filesystem::create_directories(csv_dir);

    std::ofstream fout(csv_dir / filename);
    if (!fout.is_open())
    {
        std::cerr << "Не удалось открыть " << (csv_dir / filename) << "\n";
        return -1;
    }

    fout << "p1,vol,diverged\n";
    fout << std::setprecision(9) << std::fixed;

    const std::size_t steps_t = (std::size_t)std::ceil(T_trans / dt);
    const std::size_t steps_meas = (std::size_t)std::ceil(T_meas / dt);

    const double a_step = (Na > 1) ? (a_max - a_min) / (double)(Na - 1) : 0.0;

    for (std::size_t i = 0; i < Na; ++i)
    {
        const double a = a_min + (double)i * a_step;

        std::array<double, 6> coefs = coefs_base;
        coefs[0] = a;

        const CaseISystem sys{coefs};
        const VolumeResult r = volumeNode(integrator, sys, dt, steps_t, steps_meas);

        fout << a << "," << r.volume << "," << (r.diverged ? 1 : 0) << "\n";

        std::cerr << "  a=" << a << " (" << (i + 1) << "/" << Na << ")\n";
    }

    fout.close();
    return (int)Na;
}


export int buildVolumeDt(const std::array<double, 6>& coefs_base, double dt_min, double dt_max,
                        std::size_t Ndt, double T_trans, double T_meas,
                        const std::string& filename, auto integrator)
{
    std::filesystem::path csv_dir = std::filesystem::current_path() / "csv";
    if (!std::filesystem::exists(csv_dir))
        std::filesystem::create_directories(csv_dir);

    std::ofstream fout(csv_dir / filename);
    if (!fout.is_open())
    {
        std::cerr << "Не удалось открыть " << (csv_dir / filename) << "\n";
        return -1;
    }

    fout << "dt,vol,diverged\n";
    fout << std::setprecision(9) << std::fixed;

    const double dt_step = (Ndt > 1) ? (dt_max - dt_min) / (double)(Ndt - 1) : 0.0;
    double dt = dt_min;

    for (std::size_t i = 0; i < Ndt; ++i)
    {
        const CaseISystem sys;
        const std::size_t steps_t = (std::size_t)std::ceil(T_trans / dt);
        const std::size_t steps_meas = (std::size_t)std::ceil(T_meas / dt);
        const VolumeResult r = volumeNode(integrator, sys, dt, steps_t, steps_meas);

        fout << dt << "," << r.volume << "," << (r.diverged ? 1 : 0) << "\n";

        std::cerr << "  dt=" << dt << " (" << (i + 1) << "/" << Ndt << ")\n";

        dt += dt_step;
    }

    fout.close();
    return (int)Ndt;
}
