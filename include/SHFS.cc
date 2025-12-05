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

#include "SHFS.h"
#include <limits>

namespace LD
{
    namespace SHFS
    {

        Calculater_t::Calculater_t(int theta_size, double effective_range, unsigned int start, unsigned int end) : theta_size_(theta_size), effective_range_(effective_range), start_(start), end_(end)
        {
            if (theta_size_ <= 1)
            {
                throw std::invalid_argument("Calculater_t: theta_size must be greater than 1.");
            }
            phi_size_ = 2 * theta_size - 1;
            dp_ = M_PI / (double)(theta_size_ - 1);
            theta_index_.resize(0);
            phi_index_.resize(0);
            for (int i = 0; i < theta_size_; i++)
            {
                theta_index_.emplace_back(dp_ * i);
            }
            for (int i = 0; i < phi_size_; i++)
            {
                phi_index_.emplace_back(dp_ * i);
            }
        }

        void Calculater_t::initialize()
        {
            grid_map_.clear();
            times_map_.clear();
            grid_map_.resize(theta_size_);
            times_map_.resize(theta_size_);
            for (int i = 0; i < theta_size_; ++i)
            {
                grid_map_[i].resize(phi_size_);
                for (int j = 0; j < phi_size_; ++j)
                {
                    grid_map_[i][j] = 0.0;
                }
            }
            times_map_.assign(grid_map_.begin(), grid_map_.end());
            local_pts_.clear();
            local_pts_.resize(0);
        }

        void Calculater_t::set_SHFS(std::shared_ptr<LD::NODE::nodes_t> node, const std::unordered_map<unsigned int, std::shared_ptr<LD::NODE::nodes_t>> &nodes, std::unordered_map<unsigned int, std::shared_ptr<LD::POINT::points_t>> &points)
        {
            if (!node)
            {
                throw std::invalid_argument("set_SHFS: Provided node pointer is null.");
            }
            initialize();
            set_minimumradius(node, points);
            set_Cintra(node);
            set_Cinter(node, nodes);
        }

        void Calculater_t::set_minimumradius(std::shared_ptr<LD::NODE::nodes_t> node, std::unordered_map<unsigned int, std::shared_ptr<LD::POINT::points_t>> &points)
        {
            rc_matrix_t<4, 4> w2l = node->get_world2local();
            auto leafpts_ids = node->get_leafpoints();
            double minimum_r = std::numeric_limits<double>::max();

            // function to transform from xyz to rtp
            auto to_rtp = [&minimum_r, this](x_vec_t<3> xyz)
            {
                double r = std::sqrt(xyz.x() * xyz.x() + xyz.y() * xyz.y() + xyz.z() * xyz.z());
                double t = std::acos(xyz.z() / r);
                double p = std::atan2(xyz.y(), xyz.x());
                this->local_pts_.push_back(x_vec_t<3>(r, t, p));
                minimum_r = minimum_r > r ? r : minimum_r;
            };

            for (auto &id : leafpts_ids)
            {
                x_vec_t<3> pos_w = points[id]->get_coord();
                x_vec_t<3> l2w_trans = node->get_translation();
                x_vec_t<3> pos_c = w2l.block<3, 3>(0, 0) * (pos_w - l2w_trans);
                to_rtp(pos_c);
            }

            node->set_rmin(minimum_r);
        }

        void Calculater_t::set_Cintra(std::shared_ptr<LD::NODE::nodes_t> node)
        {
            construct_pixelmap(node);
            integrate_pixelmap(node);
        }

        void Calculater_t::construct_pixelmap(std::shared_ptr<LD::NODE::nodes_t> node)
        {
            // helper function to get cosin in rtp coord system
            auto get_cosin = [](double &dt, double &dp, unsigned int theta_in, unsigned int phi_in, double theta_center, double phi_center)
            {
                x_vec_t<2> _in(theta_in * dt, phi_in * dp);
                x_vec_t<2> _cen(theta_center, phi_center);

                return std::sin(_in(0)) * std::sin(_cen(0)) * std::cos(_cen(1) - _in(1)) + std::cos(_in(0)) * std::cos(_cen(0));
            };

            for (auto &rtp : local_pts_)
            {
                int index_t = (int)(rtp(1) / dp_);
                int index_p = rtp(2) < 0 ? (int)((rtp(2) + 2 * M_PI) / dp_) : (int)(rtp(2) / dp_);
                for (int it = index_t - effective_range_; it < index_t + effective_range_ + 1; it++)
                {
                    if (it > (int)theta_size_ - 1 || it < 0)
                    {
                        // outside the theta range (vertical in rectangle)
                        continue;
                    }
                    for (int ip = index_p - effective_range_; ip < index_p + effective_range_ + 1; ip++)
                    {
                        int ip_actual = ip;
                        if (ip >= phi_size_)
                        {
                            ip_actual -= phi_size_;
                        }
                        if (ip < 0)
                        {
                            ip_actual += phi_size_;
                        }

                        double _cosin = get_cosin(dp_, dp_, it, ip_actual, rtp(1), rtp(2));
                        grid_map_[it][ip_actual] += (rtp(0) - node->get_rmin()) * std::exp(50.0 * (_cosin - 1.0));
                        times_map_[it][ip_actual]++;
                    }
                }
            }
        }

        void Calculater_t::integrate_pixelmap(std::shared_ptr<LD::NODE::nodes_t> node)
        {
            std::vector<double> coeff;
            for (int i = 0; i < 16; i++)
            {
                coeff.push_back(0.0);
            }

            double da_ = (2 * M_PI / (double)(phi_size_ - 1)) * (M_PI / (double)(theta_size_ - 1));
            for (int i = 0; i < theta_size_; i++)
            {
                double t = theta_index_[i];
                double weight = da_ * std::sin(t);
                for (int j = 0; j < phi_size_; j++)
                {
                    double p = phi_index_[j];
                    // input_dir: normalized direction vector to indicate the direction in sh base functions
                    x_vec_t<3> input_dir(std::sin(t) * std::cos(p), std::sin(t) * std::sin(p), std::cos(t));
                    // func_value:
                    double func_value = times_map_[i][j] > 0 ? 1 / ((grid_map_[i][j] / times_map_[i][j]) / node->get_rmin() + 1) : 1;
                    double weighted_func_value = weight * func_value;

                    coeff[0] += weighted_func_value * SH::SHBase00(input_dir);
                    coeff[1] += weighted_func_value * SH::SHBase1n1(input_dir);
                    coeff[2] += weighted_func_value * SH::SHBase10(input_dir);
                    coeff[3] += weighted_func_value * SH::SHBase1p1(input_dir);
                    coeff[4] += weighted_func_value * SH::SHBase2n2(input_dir);
                    coeff[5] += weighted_func_value * SH::SHBase2n1(input_dir);
                    coeff[6] += weighted_func_value * SH::SHBase20(input_dir);
                    coeff[7] += weighted_func_value * SH::SHBase2p1(input_dir);
                    coeff[8] += weighted_func_value * SH::SHBase2p2(input_dir);
                    coeff[9] += weighted_func_value * SH::SHBase3n3(input_dir);
                    coeff[10] += weighted_func_value * SH::SHBase3n2(input_dir);
                    coeff[11] += weighted_func_value * SH::SHBase3n1(input_dir);
                    coeff[12] += weighted_func_value * SH::SHBase30(input_dir);
                    coeff[13] += weighted_func_value * SH::SHBase3p1(input_dir);
                    coeff[14] += weighted_func_value * SH::SHBase3p2(input_dir);
                    coeff[15] += weighted_func_value * SH::SHBase3p3(input_dir);
                }
            }
            node->set_sh(coeff);
        }

        void Calculater_t::set_Cinter(std::shared_ptr<LD::NODE::nodes_t> node, const std::unordered_map<unsigned int, std::shared_ptr<LD::NODE::nodes_t>> &nodes)
        {
            unsigned int _parent = node->get_parent();
            if (_parent != 0)
            {
                auto _neighbor = nodes.at(_parent);
                auto node_trans = node->get_translation();
                auto _neigh_trans = _neighbor->get_translation();
                x_vec_t<3> _orient = _neigh_trans - node_trans;
                node->set_orient(_orient);
            }
            else
            {
                node->set_orient(x_vec_t<3>(1, 0, 0));
            }
        }

    } // namespace LD
} // namespace SHFS