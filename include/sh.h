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

#ifndef LD_SH_H
#define LD_SH_H

#include "type.h"

#include <Eigen/Dense>
#include <cmath>

namespace LD
{
    namespace SHFS
    {

        /**
         * @brief Provides static functions for computing spherical harmonics (SH) bases,
         * differences, rotations, and projections.
         *
         * This class encapsulates hard-coded functions to compute SH basis functions,
         * calculate differences between SH coefficient vectors, perform rotations on SH coefficients,
         * and project 3D vectors into spherical harmonics space.
         */
        class SH
        {
        public:
            // Spherical Harmonics Base Hard Code Functions

            /**
             * @brief Computes the SH basis function for order 0, degree 0.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase00(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 1, degree -1.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase1n1(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 1, degree 0.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase10(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 1, degree 1.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase1p1(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 2, degree -2.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase2n2(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 2, degree -1.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase2n1(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 2, degree 0.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase20(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 2, degree 1.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase2p1(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 2, degree 2.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase2p2(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree -3.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase3n3(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree -2.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase3n2(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree -1.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase3n1(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree 0.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase30(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree 1.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase3p1(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree 2.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase3p2(const x_vec_t<3> &coord);

            /**
             * @brief Computes the SH basis function for order 3, degree 3.
             * @param coord A 3D direction vector.
             * @return double The computed SH value.
             */
            static double SHBase3p3(const x_vec_t<3> &coord);

            // coef difference

            /**
             * @brief Computes the L2 norm of the difference between two 9-dimensional SH coefficient vectors.
             * @param a The first SH coefficient vector.
             * @param b The second SH coefficient vector.
             * @return double The L2 norm of the difference.
             */
            static double get_SHdiff(const x_vec_t<9> &a, const x_vec_t<9> &b);

            /**
             * @brief Computes the L2 norm of the difference between two 16-dimensional SH coefficient vectors,
             * based on the specified order.
             * @param a The first SH coefficient vector.
             * @param b The second SH coefficient vector.
             * @param order The order (THREE or FOUR) that determines which coefficients to consider.
             * @return double The L2 norm of the difference.
             */
            static double get_SHdiff(const x_vec_t<16> &a, const x_vec_t<16> &b, const LD::ORDER_NUM &order);

            // SHFS Rotation Functions

            /**
             * @brief Rotates a 16-dimensional SH coefficient vector using a given rotation matrix.
             * @param M The 3x3 rotation matrix.
             * @param SHCoef The SH coefficient vector before rotation.
             * @return x_vec_t<16> The rotated SH coefficient vector.
             */
            static x_vec_t<16> rotate_SH(const rc_matrix_t<3, 3> &M, const x_vec_t<16> &SHCoef);

            /**
             * @brief Rotates the SH coefficient for band L0.
             * @param M The 3x3 rotation matrix.
             * @param SHCoef_L0 The SH coefficient for band L0.
             * @return double The rotated SH coefficient for band L0.
             */
            static double rotate_SH_L0(const rc_matrix_t<3, 3> &M, const double &SHCoef_L0);

            /**
             * @brief Rotates the SH coefficients for band L1.
             * @param M The 3x3 rotation matrix.
             * @param SHCoef_L1 The SH coefficient vector for band L1.
             * @return x_vec_t<3> The rotated SH coefficient vector for band L1.
             */
            static x_vec_t<3> rotate_SH_L1(const rc_matrix_t<3, 3> &M, const x_vec_t<3> &SHCoef_L1);

            /**
             * @brief Rotates the SH coefficients for band L2.
             * @param M The 3x3 rotation matrix.
             * @param SHCoef_L2 The SH coefficient vector for band L2.
             * @return x_vec_t<5> The rotated SH coefficient vector for band L2.
             */
            static x_vec_t<5> rotate_SH_L2(const rc_matrix_t<3, 3> &M, const x_vec_t<5> &SHCoef_L2);

            /**
             * @brief Rotates the SH coefficients for band L3.
             * @param M The 3x3 rotation matrix.
             * @param SHCoef_L3 The SH coefficient vector for band L3.
             * @return x_vec_t<7> The rotated SH coefficient vector for band L3.
             */
            static x_vec_t<7> rotate_SH_L3(const rc_matrix_t<3, 3> &M, const x_vec_t<7> &SHCoef_L3);

            // Projection Functions

            /**
             * @brief Projects a 3D vector into the SH space for band L1.
             * @param vec The 3D direction vector.
             * @return x_vec_t<3> The SH coefficient vector for band L1.
             */
            static x_vec_t<3> project_SH_L1(const x_vec_t<3> &vec);

            /**
             * @brief Projects a 3D vector into the SH space for band L2.
             * @param vec The 3D direction vector.
             * @return x_vec_t<5> The SH coefficient vector for band L2.
             */
            static x_vec_t<5> project_SH_L2(const x_vec_t<3> &vec);

            /**
             * @brief Projects a 3D vector into the SH space for band L3.
             * @param vec The 3D direction vector.
             * @return x_vec_t<7> The SH coefficient vector for band L3.
             */
            static x_vec_t<7> project_SH_L3(const x_vec_t<3> &vec);
        };

    } // namespace SHFS
} // namespace LD

#endif // LD_SH_H