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

#ifndef LD_TYPE_H
#define LD_TYPE_H

/**
 * @file type.h
 * @brief Provides common type definitions and utilities for the project.
 *
 * This header defines standard aliases using Eigen types for vector and matrix
 * representations, as well as the ORDER_NUM enumeration used across the project.
 */

#include <string>
#include <vector>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cstdlib>
#include <iostream>

#include "nlohmann/json.hpp"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace LD
{

    /**
     * @brief Enumeration for the spherical harmonics order.
     */
    enum ORDER_NUM
    {
        THREE, ///< Use first 3 orders (e.g. 9 coefficients).
        FOUR   ///< Use first 4 orders (e.g. 16 coefficients).
    };

    /**
     * @brief Alias for a fixed-size Eigen column vector.
     *
     * @tparam x Dimension of the vector.
     */
    template <size_t x>
    using x_vec_t = Eigen::Matrix<double, x, 1>;

    /**
     * @brief Alias for a fixed-size Eigen matrix.
     *
     * @tparam row Number of rows.
     * @tparam column Number of columns.
     */
    template <size_t row, size_t column>
    using rc_matrix_t = Eigen::Matrix<double, row, column>;

} // namespace LD

#endif // LD_TYPE_H