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

#include "algo.h"

namespace LD
{

    FailureDetector_t::FailureDetector_t(const ORDER_NUM order, const std::string &before_path, const std::string &after_path, const unsigned int start, const unsigned int end) : SHFS_order_(order), loop_pair_(std::make_pair(start, end))
    {

        // Create the data loader
        data_loader_ = std::make_unique<graph_io>();

        // Load the "before" and "after" maps using msgpack.
        try
        {
            data_loader_->load_msgpack(before_path, before_all_nodes_, before_all_points_);
            data_loader_->load_msgpack(after_path, after_all_nodes_, after_all_points_);
        }
        catch (const std::exception &ex)
        {
            throw std::runtime_error(std::string("FailureDetector_t constructor: Failed to load msgpack files: ") + ex.what());
        }

        // Initialize the SHFS calculator with example parameters (e.g., theta_size=31, effective_range=3.0).
        shfs_cal_ = std::make_unique<SHFS::Calculater_t>(31, 3.0, start, end);

        // Compute SHFS for all nodes in the "before" and "after" maps.
        set_SHFSs_both();
    }

    FailureDetector_t::FailureDetector_t(const ORDER_NUM order, const unsigned int start, const unsigned int end, const nlohmann::json &before_json, const nlohmann::json &after_json) : SHFS_order_(order), loop_pair_(std::make_pair(start, end))
    {
        // Create the data loader
        data_loader_ = std::make_unique<graph_io>();

        try
        {
            data_loader_->load_json(before_json, before_all_nodes_, before_all_points_);
            data_loader_->load_json(after_json, after_all_nodes_, after_all_points_);
        }
        catch (const std::exception &ex)
        {
            throw std::runtime_error(std::string("FailureDetector_t JSON constructor: Failed to load JSON data: ") + ex.what());
        }

        shfs_cal_ = std::make_unique<SHFS::Calculater_t>(31, 3.0, start, end);

        set_SHFSs_both();
    }

    FailureDetector_t::~FailureDetector_t()
    {
        // Resources are automatically cleaned up by smart pointers.
    }

    void FailureDetector_t::set_SHFSs_both()
    {
        for (auto &id_node : before_all_nodes_)
        {
            shfs_cal_->set_SHFS(id_node.second, before_all_nodes_, before_all_points_);
        }
        for (auto &id_node : after_all_nodes_)
        {
            shfs_cal_->set_SHFS(id_node.second, after_all_nodes_, after_all_points_);
        }
    }

    void FailureDetector_t::set_thresholds()
    {
        for (auto &id_node : before_all_nodes_)
        {
            auto curr_thre = std::make_unique<thre_t>();
            curr_thre->set_threshold(id_node.first, before_all_nodes_, SHFS_order_);
            thresholds_[id_node.first] = std::move(curr_thre);
        }
    }

    void FailureDetector_t::derotate_both()
    {
        for (auto &id_node : before_all_nodes_)
        {
            auto curr_node = id_node.second;
            rc_matrix_t<3, 3> l2w = curr_node->get_rotation();
            auto curr_sh = curr_node->get_sh16();
            auto derot = SHFS::SH::rotate_SH(l2w, curr_sh);
            std::vector<double> derot_vec;
            for (int i = 0; i < 16; i++)
            {
                derot_vec.push_back(derot(i));
            }
            before_derotated_SH_[id_node.first] = derot_vec;
        }

        for (auto &id_node : after_all_nodes_)
        {
            auto curr_node = id_node.second;
            rc_matrix_t<3, 3> l2w = curr_node->get_rotation();
            auto curr_sh = curr_node->get_sh16();
            auto derot = SHFS::SH::rotate_SH(l2w, curr_sh);
            std::vector<double> derot_vec;
            for (int i = 0; i < 16; i++)
            {
                derot_vec.push_back(derot(i));
            }
            after_derotated_SH_[id_node.first] = derot_vec;
        }
    }

    void FailureDetector_t::select_candidates()
    {
        // candidates come from: 1. loop closing pair 2. rmin 3. derotated sh 4. orient
        // first part, loop closing pair
        failure_candidates_.insert(loop_pair_.first);
        failure_candidates_.insert(loop_pair_.second);
        for (auto &edge : before_all_nodes_[loop_pair_.first]->get_edges(7))
            failure_candidates_.insert(edge);
        for (auto &edge : before_all_nodes_[loop_pair_.second]->get_edges(7))
            failure_candidates_.insert(edge);

        // second part, rmin
        for (auto id_node : before_all_nodes_)
        {
            auto _id = id_node.first;
            auto _node_before = id_node.second;
            auto _node_after = after_all_nodes_[_id];
            double radius_diff = std::abs(_node_after->get_rmin() - _node_before->get_rmin());
            if (radius_diff >= thresholds_[_id]->get_r())
                failure_candidates_.insert(_id);
        }

        // third part, sh
        for (auto id_sh : before_derotated_SH_)
        {
            auto _id = id_sh.first;
            auto _sh_before = id_sh.second;
            auto _sh_after = after_derotated_SH_[_id];
            double sh_diff = SHFS::SH::get_SHdiff(x_vec_t<16>(_sh_after.data()), x_vec_t<16>(_sh_before.data()), SHFS_order_);
            if (sh_diff >= thresholds_[_id]->get_sh())
                failure_candidates_.insert(_id);
        }

        // fourth part, orient
        for (auto id_node : before_all_nodes_)
        {
            auto _id = id_node.first;
            auto _node_before_orient = id_node.second->get_orient();
            auto _node_after_orient = after_all_nodes_[_id]->get_orient();
            double orient_diff = std::acos(_node_before_orient.dot(_node_after_orient) / (_node_before_orient.norm() * _node_after_orient.norm())) * 180.0 / M_PI;

            double diff_o = orient_diff > 90 ? 180.0 - orient_diff : orient_diff;

            if (diff_o >= thresholds_[_id]->get_o())
                failure_candidates_.insert(_id);
        }

        std::cout << "Select " << failure_candidates_.size() << " candidates to check." << std::endl;
    }

    bool FailureDetector_t::check_freespace()
    {
        bool violation = false;
        auto whether_violate = [](const std::shared_ptr<NODE::nodes_t> &node1, const std::shared_ptr<NODE::nodes_t> &node2) -> bool
        {
            // true for violate, false for not violate
            bool wv = false;
            x_vec_t<3> node1_center = node1->get_translation();
            x_vec_t<3> node2_center = node2->get_translation();
            double distance = (node1_center - node2_center).norm();
            if (distance < (node1->get_rmin() + node2->get_rmin()))
                wv = true;
            return wv;
        };

        auto print_coord = [](const std::shared_ptr<NODE::nodes_t> &node)
        {
            x_vec_t<3> center = node->get_translation();
            std::cout << center.x() << " " << center.y() << " " << center.z() << " " << node->get_rmin() << std::endl;
        };

        bool detected = false;
        for (auto &cand_id : failure_candidates_)
        {
            auto candidate = after_all_nodes_[cand_id];
            for (auto &id_node : after_all_nodes_)
            {
                auto _id = id_node.first;
                auto _node = id_node.second;
                auto _edges = candidate->get_edges();
                if (_id == cand_id || (std::find(_edges.begin(), _edges.end(), _id) != _edges.end()))
                    continue;
                if (whether_violate(candidate, _node))
                {
                    violation = true;
                    detected = true;
                    std::cout << "Violation detected between node " << candidate->get_id() << " and " << _node->get_id() << std::endl;
                    print_coord(candidate);
                    print_coord(_node);
                    break;
                }
            }
            if (detected)
                break;
        }
        return !violation;
    }

    bool FailureDetector_t::check()
    {
        set_thresholds();
        derotate_both();
        select_candidates();
        return check_freespace();
    }

} // namespace LD