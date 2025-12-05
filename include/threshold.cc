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

#include "threshold.h"

namespace LD
{

    thre_t::thre_t() : r_(0.0), sh_(0.0), o_(0.0) {}

    void thre_t::set_threshold(unsigned int id, const std::unordered_map<unsigned int, std::shared_ptr<LD::NODE::nodes_t>> &nodes, LD::ORDER_NUM order)
    {
        // Check if the node with the given id exists in the map.
        auto it = nodes.find(id);
        if (it == nodes.end())
        {
            throw std::invalid_argument("set_threshold: Node with the specified id not found.");
        }
        auto current_node = nodes.at(id);
        auto curr_rmin = current_node->get_rmin();
        auto curr_sh = current_node->get_sh16(); // can be changed to sh9
        auto curr_orient = current_node->get_orient();
        auto edges_ids = current_node->get_edges(5);
        for (auto edge_id : edges_ids)
        {
            auto neighbor = nodes.at(edge_id);
            auto neigh_rmin = neighbor->get_rmin();
            auto neigh_sh = neighbor->get_sh16(); // can be changed to sh9

            r_ = std::max(r_, std::abs(curr_rmin - neigh_rmin));
            sh_ = std::max(sh_, SHFS::SH::get_SHdiff(curr_sh, neigh_sh, order));
        }

        auto neigh_orient = nodes.at(current_node->get_parent())->get_orient();
        double diff_o = std::acos(curr_orient.dot(neigh_orient) / (curr_orient.norm() * neigh_orient.norm())) * 180.0 / M_PI;
        o_ = diff_o > 90 ? 180.0 - diff_o : diff_o;
    }

    double thre_t::get_r() const
    {
        return r_;
    }

    double thre_t::get_sh() const
    {
        return sh_;
    }

    double thre_t::get_o() const
    {
        return o_;
    }

} // namespace LD