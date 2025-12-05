/*
 * Fast Structural Representation and Structure-aware Loop Closing
 * Copyright (C) 2022  The National Institute of Advanced Industrial
 * Science and Technology (AIST)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "sh.h"

namespace LD
{
    namespace SHFS
    {

        // --- Spherical Harmonics Base Functions ---

        double SH::SHBase00(const x_vec_t<3> &coord)
        {
            // 0.5 * sqrt(1/pi)
            return 0.282095;
        }

        double SH::SHBase1n1(const x_vec_t<3> &coord)
        {
            // sqrt(3/(4pi)) * y
            return 0.488603 * coord.y();
        }

        double SH::SHBase10(const x_vec_t<3> &coord)
        {
            // sqrt(3/(4pi)) * z
            return 0.488603 * coord.z();
        }

        double SH::SHBase1p1(const x_vec_t<3> &coord)
        {
            // sqrt(3/(4pi)) * x
            return 0.488603 * coord.x();
        }

        double SH::SHBase2n2(const x_vec_t<3> &coord)
        {
            // 0.5 * sqrt(15/pi) * x * y
            return 1.092548 * coord.x() * coord.y();
        }

        double SH::SHBase2n1(const x_vec_t<3> &coord)
        {
            // 0.5 * sqrt(15/pi) * y * z
            return 1.092548 * coord.y() * coord.z();
        }

        double SH::SHBase20(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(5/pi) * (-x^2-y^2+2z^2)
            return 0.315392 * (-coord.x() * coord.x() - coord.y() * coord.y() + 2.0 * coord.z() * coord.z());
        }

        double SH::SHBase2p1(const x_vec_t<3> &coord)
        {
            // 0.5 * sqrt(15/pi) * x * z
            return 1.092548 * coord.x() * coord.z();
        }

        double SH::SHBase2p2(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(15/pi) * (x^2 - y^2)
            return 0.546274 * (coord.x() * coord.x() - coord.y() * coord.y());
        }

        double SH::SHBase3n3(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(35 / (2*pi)) * (3*x^2 - y^2) * y
            return 0.590044 * (3 * coord.x() * coord.x() - coord.y() * coord.y()) * coord.y();
        }

        double SH::SHBase3n2(const x_vec_t<3> &coord)
        {
            // 0.5 * sqrt(105 / pi) * x * y * z
            return 2.890611 * coord.x() * coord.y() * coord.z();
        }

        double SH::SHBase3n1(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(21 / (2*pi)) * y * (4 * z^2 - x^2 - y^2)
            return 0.457046 * coord.y() * (4 * coord.z() * coord.z() - coord.x() * coord.x() - coord.y() * coord.y());
        }

        double SH::SHBase30(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(7 / pi) * z * (2 * z^2 - 3 * x^2 - 3 * y^2)
            return 0.373176 * coord.z() * (2 * coord.z() * coord.z() - 3 * coord.x() * coord.x() - 3 * coord.y() * coord.y());
        }

        double SH::SHBase3p1(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(21 / (2 * pi)) * x * (4 * z^2 - x^2 - y^2)
            return 0.457046 * coord.x() * (4 * coord.z() * coord.z() - coord.x() * coord.x() - coord.y() * coord.y());
        }

        double SH::SHBase3p2(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(105 / pi) * (x^2 - y^2) * z
            return 1.445306 * coord.z() * (coord.x() * coord.x() - coord.y() * coord.y());
        }

        double SH::SHBase3p3(const x_vec_t<3> &coord)
        {
            // 0.25 * sqrt(35 / (2 * pi)) * (x^2 - 3 * y^2) * x
            return 0.590044 * (coord.x() * coord.x() - 3 * coord.y() * coord.y()) * coord.x();
        }

        // --- Coefficient Difference Functions ---

        double SH::get_SHdiff(const x_vec_t<9> &a, const x_vec_t<9> &b)
        {
            x_vec_t<9> sub = a - b;
            double norm = sub.norm();
            return norm * norm;
        }

        double SH::get_SHdiff(const x_vec_t<16> &a, const x_vec_t<16> &b, const LD::ORDER_NUM &order)
        {
            x_vec_t<16> sub = a - b;
            double norm = sub.norm();
            if (order == LD::ORDER_NUM::FOUR)
                norm = sub.norm();
            else if (order == LD::ORDER_NUM::THREE)
            {
                std::vector<double> vec;
                for (int i = 0; i < 9; i++)
                    vec.push_back(sub(i));
                x_vec_t<9> sub_9(vec.data());
                norm = sub_9.norm();
            }
            return norm * norm;
        }

        // --- SHFS Rotation Functions ---

        x_vec_t<3> SH::project_SH_L1(const x_vec_t<3> &vec)
        {
            double r = vec.norm();
            double x = vec.x() / r;
            double y = vec.y() / r;
            double z = vec.z() / r;
            x_vec_t<3> normalized(x, y, z);
            std::vector<double> proj = {SH::SHBase1n1(normalized), SH::SHBase10(normalized), SH::SHBase1p1(normalized)};
            x_vec_t<3> ret(proj.data());
            return ret;
        }

        x_vec_t<5> SH::project_SH_L2(const x_vec_t<3> &vec)
        {
            double r = vec.norm();
            double x = vec.x() / r;
            double y = vec.y() / r;
            double z = vec.z() / r;
            x_vec_t<3> normalized(x, y, z);
            std::vector<double> proj = {SH::SHBase2n2(normalized), SH::SHBase2n1(normalized), SH::SHBase20(normalized), SH::SHBase2p1(normalized), SH::SHBase2p2(normalized)};
            x_vec_t<5> ret(proj.data());
            return ret;
        }

        x_vec_t<7> SH::project_SH_L3(const x_vec_t<3> &vec)
        {
            double r = vec.norm();
            double x = vec.x() / r;
            double y = vec.y() / r;
            double z = vec.z() / r;
            x_vec_t<3> normalized(x, y, z);
            std::vector<double> proj = {SH::SHBase3n3(normalized), SH::SHBase3n2(normalized), SH::SHBase3n1(normalized), SH::SHBase30(normalized), SH::SHBase3p1(normalized), SH::SHBase3p2(normalized), SH::SHBase3p3(normalized)};
            x_vec_t<7> ret(proj.data());
            return ret;
        }

        double SH::rotate_SH_L0(const rc_matrix_t<3, 3> &M, const double &SHCoef_L0)
        {
            return SHCoef_L0;
        }

        x_vec_t<3> SH::rotate_SH_L1(const rc_matrix_t<3, 3> &M, const x_vec_t<3> &SHCoef_L1)
        {
            const double INV_C = std::sqrt(4 * M_PI / 3);
            rc_matrix_t<3, 3> INV_A;
            INV_A << 0.0, 0.0, INV_C,
                INV_C, 0.0, 0.0,
                0.0, INV_C, 0.0;

            auto S_col_0 = project_SH_L1(M.col(0));
            auto S_col_1 = project_SH_L1(M.col(1));
            auto S_col_2 = project_SH_L1(M.col(2));

            rc_matrix_t<3, 3> S;
            S << S_col_0(0), S_col_1(0), S_col_2(0),
                S_col_0(1), S_col_1(1), S_col_2(1),
                S_col_0(2), S_col_1(2), S_col_2(2);

            x_vec_t<3> x = S * (INV_A * SHCoef_L1);

            return x;
        }

        x_vec_t<5> SH::rotate_SH_L2(const rc_matrix_t<3, 3> &M, const x_vec_t<5> &SHCoef_L2)
        {
            // select 5 random vectos as [1,0,0], [0,0,1], [K,K,0], [K,0,K], [0,K,K]
            // K = sqrt(2) / 2
            double K = 0.7071067811865475;
            x_vec_t<3> N2(K, K, 0);
            x_vec_t<3> N3(K, 0, K);
            x_vec_t<3> N4(0, K, K);

            double A_coef = 0.91529123286551084;

            x_vec_t<5> invAx;
            invAx << A_coef * (SHCoef_L2(1) - SHCoef_L2(3) + 2 * SHCoef_L2(4)),
                A_coef * (SHCoef_L2(0) - SHCoef_L2(3) + SHCoef_L2(4)) + A_coef * 1.732050808 * SHCoef_L2(2),
                2 * A_coef * SHCoef_L2(0),
                2 * A_coef * SHCoef_L2(3),
                2 * A_coef * SHCoef_L2(1);

            auto S_col_0 = project_SH_L2(M.col(0));
            auto S_col_1 = project_SH_L2(M.col(2));
            auto S_col_2 = project_SH_L2(M * N2);
            auto S_col_3 = project_SH_L2(M * N3);
            auto S_col_4 = project_SH_L2(M * N4);

            rc_matrix_t<5, 5> S;
            S << S_col_0(0), S_col_1(0), S_col_2(0), S_col_3(0), S_col_4(0),
                S_col_0(1), S_col_1(1), S_col_2(1), S_col_3(1), S_col_4(1),
                S_col_0(2), S_col_1(2), S_col_2(2), S_col_3(2), S_col_4(2),
                S_col_0(3), S_col_1(3), S_col_2(3), S_col_3(3), S_col_4(3),
                S_col_0(4), S_col_1(4), S_col_2(4), S_col_3(4), S_col_4(4);

            return S * invAx;
        }

        x_vec_t<7> SH::rotate_SH_L3(const rc_matrix_t<3, 3> &M, const x_vec_t<7> &SHCoef_L3)
        {
            // select 7 random vectos as [1,0,0], [0,0,1], [K,K,0], [K,0,K], [0,K,K], [K0,K0,K0], [0,K1,2*K1]
            // K = sqrt(2) / 2, K0 = sqrt(3) / 3, K1 = sqrt(5) / 5
            double K = 0.7071067811865475;
            double K0 = 0.5773502692;
            double K1 = 0.4472135955;
            x_vec_t<3> N0(1, 0, 0);
            x_vec_t<3> N1(0, 0, 1);
            x_vec_t<3> N2(K, K, 0);
            x_vec_t<3> N3(K, 0, K);
            x_vec_t<3> N4(0, K, K);
            x_vec_t<3> N5(K0, K0, K0);
            x_vec_t<3> N6(0, K1, 2 * K1);

            rc_matrix_t<7, 7> INV_A;
            INV_A << 1.906637, 0., -0.273495, 0., 0.273495, -1.037843, 1.906637,
                3.177729, 0., -1.914468, 1.339850, 3.008449, -3.459475, 2.3303346,
                5.392785, -1.95698, -0.773562, 0., 2.320686, -2.935462, 1.7975950,
                5.392785, -1.95698, -0.773562, 0., 3.867810, -2.935462, 2.9959917,
                6.591182, -1.95698, -2.320686, 0., 5.414934, -6.849411, 4.1943884,
                0., 1.797597, 0., 0., 0., 0., 0.,
                -2.36854, 0., 3.0577721, 0., -3.05777, 3.8678107, -2.368539;

            auto S_col_0 = project_SH_L3(M * N0);
            auto S_col_1 = project_SH_L3(M * N1);
            auto S_col_2 = project_SH_L3(M * N2);
            auto S_col_3 = project_SH_L3(M * N3);
            auto S_col_4 = project_SH_L3(M * N4);
            auto S_col_5 = project_SH_L3(M * N5);
            auto S_col_6 = project_SH_L3(M * N6);

            rc_matrix_t<7, 7> S;
            S << S_col_0(0), S_col_1(0), S_col_2(0), S_col_3(0), S_col_4(0), S_col_5(0), S_col_6(0),
                S_col_0(1), S_col_1(1), S_col_2(1), S_col_3(1), S_col_4(1), S_col_5(1), S_col_6(1),
                S_col_0(2), S_col_1(2), S_col_2(2), S_col_3(2), S_col_4(2), S_col_5(2), S_col_6(2),
                S_col_0(3), S_col_1(3), S_col_2(3), S_col_3(3), S_col_4(3), S_col_5(3), S_col_6(3),
                S_col_0(4), S_col_1(4), S_col_2(4), S_col_3(4), S_col_4(4), S_col_5(4), S_col_6(4),
                S_col_0(5), S_col_1(5), S_col_2(5), S_col_3(5), S_col_4(5), S_col_5(5), S_col_6(5),
                S_col_0(6), S_col_1(6), S_col_2(6), S_col_3(6), S_col_4(6), S_col_5(6), S_col_6(6);

            x_vec_t<7> ret = S * (INV_A * SHCoef_L3);
            return ret;
        }

        x_vec_t<16> SH::rotate_SH(const rc_matrix_t<3, 3> &M, const x_vec_t<16> &SHCoef)
        {
            double coeff_L0 = SHCoef(0);
            x_vec_t<3> coeff_L1(SHCoef(1), SHCoef(2), SHCoef(3));
            x_vec_t<5> coeff_L2;
            coeff_L2 << SHCoef(4), SHCoef(5), SHCoef(6), SHCoef(7), SHCoef(8);
            x_vec_t<7> coeff_L3;
            coeff_L3 << SHCoef(9), SHCoef(10), SHCoef(11), SHCoef(12), SHCoef(13), SHCoef(14), SHCoef(15);

            coeff_L0 = rotate_SH_L0(M, coeff_L0);
            coeff_L1 = rotate_SH_L1(M, coeff_L1);
            coeff_L2 = rotate_SH_L2(M, coeff_L2);
            coeff_L3 = rotate_SH_L3(M, coeff_L3);

            x_vec_t<16> rotated;
            rotated << coeff_L0, coeff_L1, coeff_L2, coeff_L3;
            return rotated;
        }

    } // namespace SHFS
} // namespace LD