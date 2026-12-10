module;

#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <string>
#include <cstddef>
#include <iomanip>
#include <unordered_set>

#include <Eigen/Dense>

export module basin;

import system;

// Бассейн притяжения в двумерном сечении фазового пространства.
//
// Одна координата фиксируется (fixed_idx = fixed_val), две другие
// пробегают прямоугольную сетку N1 x N2. Для каждого начального условия
// выполняется интегрирование до T_max; если по дороге
// R^2 = x^2 + y^2 + z^2 превысило R_max^2, точка относится к бассейну
// бесконечности (class = 1), иначе — к бассейну аттрактора (class = 0).
//
// CSV: p1,p2,class. p1 — координата i1, p2 — координата i2.
export int buildBasin(const std::array<double, 6>& coefs_base, double dt,
                      int fixed_idx, double fixed_val,
                      int i1, double p1_min, double p1_max, std::size_t N1,
                      int i2, double p2_min, double p2_max, std::size_t N2,
                      double T_max, double R_max,
                      const std::string& filename, auto integrator)
{
    std::filesystem::path csv_dir = std::filesystem::current_path() / "csv" / "lab4";
    if (!std::filesystem::exists(csv_dir))
        std::filesystem::create_directories(csv_dir);

    std::ofstream fout(csv_dir / filename);
    if (!fout.is_open())
    {
        std::cerr << "Не удалось открыть " << (csv_dir / filename) << "\n";
        return -1;
    }

    fout << "p1,p2,class,nx,ny,nz\n";
    fout << std::setprecision(9) << std::fixed;

    const CaseISystem sys{coefs_base};

    const std::size_t steps_max = (std::size_t)std::ceil(T_max / dt);
    const double R2 = R_max * R_max;

    const double s1 = (N1 > 1) ? (p1_max - p1_min) / (double)(N1 - 1) : 0.0;
    const double s2 = (N2 > 1) ? (p2_max - p2_min) / (double)(N2 - 1) : 0.0;

    std::size_t n_attr = 0;
    std::size_t n_inf = 0;
    
    double delta = 0.001;

    for (std::size_t a = 0; a < N1; ++a)
    {
        const double p1 = p1_min + (double)a * s1;

        for (std::size_t b = 0; b < N2; ++b)
        {
            const double p2 = p2_min + (double)b * s2;

            State s{0.0, 0.0, 0.0};
            s[fixed_idx] = fixed_val;
            s[i1] = p1;
            s[i2] = p2;

            int cls = 0;

            for (std::size_t i = 0; i < 4000; ++i)
            {
                s = integrator(s, dt, sys);
                if (!s.allFinite() || s.squaredNorm() > R2)
                {
                    cls = 1;
                    break;
                }
            }

            State ps = s;
            State cs = s;

            std::unordered_set<long long> ux, uy, uz;

            for (std::size_t i = 0; i < steps_max; ++i)
            {
                s = integrator(s, dt, sys);

                if (!s.allFinite() || s.squaredNorm() > R2)
                {
                    cls = 1;
                    break;
                }

                State ns = s;

                if (cs[0] > ps[0] && cs[0] > ns[0])
                    ux.insert(std::llround(cs[0] / delta));
                if (cs[1] > ps[1] && cs[1] > ns[1])
                    uy.insert(std::llround(cs[1] / delta));
                if (cs[2] > ps[2] && cs[2] > ns[2])
                    uz.insert(std::llround(cs[2] / delta));

                ps = cs;
                cs = ns;
            }

            fout << p1 << "," << p2 << "," << cls << "," << ux.size() << "," << uy.size() << ","
                 << uz.size() << "\n";

            if (cls == 0) ++n_attr;
            else ++n_inf;
        }

        if ((a + 1) % 20 == 0 || a + 1 == N1)
            std::cerr << "  " << (a + 1) << "/" << N1
                      << " attr=" << n_attr << " inf=" << n_inf << "\n";
    }

    fout.close();

    std::cerr << "  basin " << filename << ": аттрактор " << n_attr
              << ", бесконечность " << n_inf
              << " (" << (100.0 * (double)n_attr / (double)(N1 * N2)) << "%)\n";

    return (int)(N1 * N2);
}
