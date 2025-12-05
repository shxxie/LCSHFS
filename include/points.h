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

#ifndef LD_POINTS_H
#define LD_POINTS_H

#include "type.h"

namespace LD
{
    namespace POINT
    {

        /**
         * @brief Represents a 3D point in world coordinates.
         *
         * The points_t class encapsulates the identification and coordinate
         * information for a point in 3D space. It provides constructors to initialize
         * the point and methods to modify and retrieve its coordinates.
         */
        class points_t
        {
        public:
            /**
             * @brief Constructs a new points_t object with the specified ID and coordinates.
             *
             * @param id The identifier of the point.
             * @param coord_w A vector representing the world coordinates (must have 3 elements).
             * @throw std::invalid_argument if coord_w.size() is not 3.
             */
            explicit points_t(const unsigned int id, const std::vector<double> &coord_w);

            /**
             * @brief Constructs a new points_t object with the specified ID and coordinates.
             *
             * @param id The identifier of the point.
             * @param coord_w A 3-dimensional Eigen vector representing the world coordinates.
             */
            explicit points_t(const unsigned int id, const x_vec_t<3> &coord_w);

            /**
             * @brief Copy constructor.
             *
             * @param p The points_t object to copy from.
             */
            points_t(const points_t &p);

            /**
             * @brief Default constructor.
             */
            points_t() = default;

            /**
             * @brief Destructor.
             */
            ~points_t() = default;

            /**
             * @brief Sets the world coordinates using a vector.
             *
             * @param coord_w A vector representing the world coordinates (must have 3 elements).
             * @throw std::invalid_argument if coord_w.size() is not 3.
             */
            void set_coord(const std::vector<double> &coord_w);

            /**
             * @brief Sets the world coordinates using an Eigen vector.
             *
             * @param coord_w A 3-dimensional Eigen vector representing the world coordinates.
             */
            void set_coord(const x_vec_t<3> &coord_w);

            /**
             * @brief Gets the world coordinates.
             *
             * @return x_vec_t<3> The 3-dimensional Eigen vector representing the world coordinates.
             * @throw std::runtime_error if the internal coordinate vector is invalid.
             */
            x_vec_t<3> get_coord() const;

            /**
             * @brief Gets the identifier of the point.
             *
             * @return unsigned int The point's identifier.
             */
            unsigned int get_id() const;

        private:
            unsigned int id_;             ///< Identifier for the point.
            std::vector<double> coord_w_; ///< World coordinates (expected to have exactly 3 elements).

            // Declare the JSON serialization functions as friends to allow access to private members.
            friend void to_json(nlohmann::json &j, const points_t &p);
            friend void from_json(const nlohmann::json &j, points_t &p);
        };

        // JSON serialization functions
        void to_json(nlohmann::json &j, const points_t &p);
        void from_json(const nlohmann::json &j, points_t &p);

    } // namespace POINT
} // namespace LD

#endif // LD_POINTS_H