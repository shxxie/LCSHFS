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

#include "nodes.h"

namespace LD
{
    namespace NODE
    {

        // JSON serialization: Converts a nodes_t object into a JSON object.
        void to_json(nlohmann::json &j, const nodes_t &n)
        {
            j = nlohmann::json{
                {"id", n.id_},
                {"rotation", n.rotation_},
                {"translation", n.translation_},
                {"edges", n.edges_},
                {"leaves", n.leaves_},
                {"parent", n.parent_},
                {"r_min", n.r_min_},
                {"sh", n.sh_}};
        }

        // JSON deserialization: Populates a nodes_t object from a JSON object.
        void from_json(const nlohmann::json &j, nodes_t &n)
        {
            j.at("id").get_to(n.id_);
            j.at("rotation").get_to(n.rotation_);
            j.at("translation").get_to(n.translation_);
            j.at("edges").get_to(n.edges_);
            j.at("leaves").get_to(n.leaves_);
            j.at("parent").get_to(n.parent_);
            j.at("r_min").get_to(n.r_min_);
            j.at("sh").get_to(n.sh_);
        }

        nodes_t::nodes_t(const std::vector<double> &rot,
                         const std::vector<double> &trans,
                         const std::vector<unsigned int> &edges,
                         const std::vector<unsigned int> &leaves)
            : rotation_(rot), translation_(trans), edges_(edges), leaves_(leaves),
              parent_(0), r_min_(0.0)
        {
            if (rotation_.empty() || translation_.empty())
            {
                throw std::invalid_argument("nodes_t: Rotation and translation vectors cannot be empty.");
            }
        }

        nodes_t::nodes_t(const nodes_t &n)
            : id_(n.id_),
              rotation_(n.rotation_),
              translation_(n.translation_),
              edges_(n.edges_),
              leaves_(n.leaves_),
              parent_(n.parent_),
              r_min_(n.r_min_),
              sh_(n.sh_),
              orient_(n.orient_)
        {
        }

        void nodes_t::set_rotation(const std::vector<double> &rot)
        {
            if (rot.empty())
            {
                throw std::invalid_argument("set_rotation: Rotation vector cannot be empty.");
            }
            rotation_ = rot;
        }

        void nodes_t::set_translation(const std::vector<double> &trans)
        {
            if (trans.empty())
            {
                throw std::invalid_argument("set_translation: Translation vector cannot be empty.");
            }
            translation_ = trans;
        }

        rc_matrix_t<4, 4> nodes_t::get_local2world() const
        {
            rc_matrix_t<4, 4> l2w = rc_matrix_t<4, 4>::Identity();
            rc_matrix_t<3, 3> rot = get_rotation();
            x_vec_t<3> trans = get_translation();
            l2w << rot(0, 0), rot(0, 1), rot(0, 2), trans(0),
                rot(1, 0), rot(1, 1), rot(1, 2), trans(1),
                rot(2, 0), rot(2, 1), rot(2, 2), trans(2),
                0.0, 0.0, 0.0, 1.0;
            return l2w;
        }

        rc_matrix_t<4, 4> nodes_t::get_world2local() const
        {
            rc_matrix_t<4, 4> w2l = rc_matrix_t<4, 4>::Identity();
            rc_matrix_t<3, 3> rot = get_rotation().transpose();
            x_vec_t<3> trans = -1 * get_rotation().transpose() * get_translation();
            w2l << rot(0, 0), rot(0, 1), rot(0, 2), trans(0),
                rot(1, 0), rot(1, 1), rot(1, 2), trans(1),
                rot(2, 0), rot(2, 1), rot(2, 2), trans(2),
                0.0, 0.0, 0.0, 1.0;
            return w2l;
        }

        x_vec_t<3> nodes_t::get_translation() const
        {
            // translation l2w, camera center
            return x_vec_t<3>(translation_.data());
        }

        rc_matrix_t<3, 3> nodes_t::get_rotation() const
        {
            // rotation l2w
            Eigen::Quaterniond quaternion(rotation_.data());
            rc_matrix_t<3, 3> rot_mat = quaternion.toRotationMatrix();
            return rot_mat;
        }

        void nodes_t::insert_edge(const unsigned int edge)
        {
            edges_.push_back(edge);
        }

        void nodes_t::insert_leaf(const unsigned int leaf)
        {
            leaves_.push_back(leaf);
        }

        std::vector<unsigned int> nodes_t::get_edges() const
        {
            return edges_;
        }

        std::vector<unsigned int> nodes_t::get_edges(int number) const
        {
            if (number < 0)
            {
                throw std::invalid_argument("get_edges: 'number' must be non-negative.");
            }
            if (static_cast<size_t>(number) > edges_.size())
            {
                return edges_;
            }
            return std::vector<unsigned int>(edges_.begin(), edges_.begin() + number);
        }

        std::vector<unsigned int> nodes_t::get_leafpoints() const
        {
            return leaves_;
        }

        unsigned int nodes_t::get_parent() const
        {
            return parent_;
        }

        void nodes_t::set_sh(const std::vector<double> &sh)
        {
            sh_ = sh;
        }

        x_vec_t<9> nodes_t::get_sh9() const
        {
            if (sh_.size() < 9)
            {
                throw std::runtime_error("get_sh9: Not enough SH coefficients.");
            }
            x_vec_t<9> vec;
            for (int i = 0; i < 9; ++i)
            {
                vec(i) = sh_[i];
            }
            return vec;
        }

        x_vec_t<16> nodes_t::get_sh16() const
        {
            if (sh_.size() < 16)
            {
                throw std::runtime_error("get_sh16: Not enough SH coefficients.");
            }
            x_vec_t<16> vec;
            for (int i = 0; i < 16; ++i)
            {
                vec(i) = sh_[i];
            }
            return vec;
        }

        void nodes_t::set_rmin(const double r)
        {
            r_min_ = r;
        }

        double nodes_t::get_rmin() const
        {
            return r_min_;
        }

        void nodes_t::set_orient(const x_vec_t<3> o)
        {
            orient_.resize(3);
            orient_[0] = o(0);
            orient_[1] = o(1);
            orient_[2] = o(2);
        }

        x_vec_t<3> nodes_t::get_orient() const
        {
            if (orient_.size() < 3)
            {
                throw std::runtime_error("get_orient: Orientation vector is not set.");
            }
            x_vec_t<3> vec;
            vec << orient_[0], orient_[1], orient_[2];
            return vec;
        }

        unsigned int nodes_t::get_id() const
        {
            return id_;
        }

    } // namespace NODE
} // namespace LD
