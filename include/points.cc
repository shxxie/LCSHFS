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

#include "points.h"

namespace LD
{
    namespace POINT
    {

        // JSON serialization: Converts a points_t object to a JSON object.
        void to_json(nlohmann::json &j, const points_t &p)
        {
            j = nlohmann::json{
                {"id", p.id_},
                {"coord_w", p.coord_w_}};
        }

        // JSON deserialization: Constructs a points_t object from a JSON object.
        void from_json(const nlohmann::json &j, points_t &p)
        {
            j.at("id").get_to(p.id_);
            j.at("coord_w").get_to(p.coord_w_);
        }

        points_t::points_t(const unsigned int id, const std::vector<double> &coord_w)
            : id_(id), coord_w_(coord_w)
        {
            if (coord_w.size() != 3)
            {
                throw std::invalid_argument("points_t: Coordinate vector must have exactly 3 elements.");
            }
        }

        points_t::points_t(const unsigned int id, const x_vec_t<3> &coord_w)
            : id_(id), coord_w_{coord_w(0), coord_w(1), coord_w(2)}
        {
            // x_vec_t<3> always has 3 elements, so no error check is necessary.
        }

        points_t::points_t(const points_t &p)
            : id_(p.id_), coord_w_(p.coord_w_)
        {
        }

        void points_t::set_coord(const std::vector<double> &coord_w)
        {
            coord_w_.clear();
            coord_w_.resize(0);
            for (auto &coord : coord_w)
            {
                coord_w_.push_back(coord);
            }
            if (coord_w.size() != 3)
            {
                throw std::invalid_argument("points_t::set_coord: Coordinate vector must have exactly 3 elements.");
            }
        }

        void points_t::set_coord(const x_vec_t<3> &coord_w)
        {
            coord_w_.clear();
            coord_w_.resize(0);
            for (int i = 0; i < 3; i++)
            {
                coord_w_.push_back(coord_w(i));
            }
        }

        x_vec_t<3> points_t::get_coord() const
        {
            if (coord_w_.size() != 3)
            {
                throw std::runtime_error("points_t::get_coord: Invalid coordinate vector size.");
            }
            x_vec_t<3> ret(coord_w_.data());
            return ret;
        }

        unsigned int points_t::get_id() const
        {
            return id_;
        }

    } // namespace POINT
} // namespace LD