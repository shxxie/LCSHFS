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

#ifndef LD_ALGO_H
#define LD_ALGO_H

#include "nodes.h"
#include "type.h"
#include "points.h"
#include "sh.h"
#include "io.h"
#include "SHFS.h"
#include "threshold.h"

namespace LD
{

    /**
     * @brief Loop failure detector based on Structural Representation and SHFS.
     *
     * The FailureDetector_t class loads map data from files or JSON, computes spherical harmonics
     * features (SHFS) for nodes, sets thresholds, and checks whether a loop is correct.
     */
    class FailureDetector_t
    {
    public:
        /**
         * @brief Constructs a FailureDetector_t object using msgpack file paths.
         *
         * @param order Number of SH orders used.
         * @param before_path File path for the "before" map data.
         * @param after_path File path for the "after" map data.
         * @param start Start node id of the loop.
         * @param end End node id of the loop.
         *
         * @throw std::runtime_error if file loading fails.
         */
        FailureDetector_t(const ORDER_NUM order, const std::string &before_path, const std::string &after_path, const unsigned int start, const unsigned int end);

        /**
         * @brief Constructs a FailureDetector_t object using JSON data.
         *
         * @param order Number of SH orders used.
         * @param start Start node id of the loop.
         * @param end End node id of the loop.
         * @param before_json JSON data for the "before" map.
         * @param after_json JSON data for the "after" map.
         */
        FailureDetector_t(const ORDER_NUM order, const unsigned int start, const unsigned int end, const nlohmann::json &before_json, const nlohmann::json &after_json);

        /**
         * @brief Destructor.
         */
        ~FailureDetector_t();

        /**
         * @brief Executes the loop failure check algorithm.
         *
         * @return true if the loop is correct; false if the loop is wrong.
         */
        bool check();

    private:
        ORDER_NUM SHFS_order_;                  ///< SH order for feature computations.
        std::unique_ptr<graph_io> data_loader_; ///< Loader for map data.

        std::pair<unsigned int, unsigned int> loop_pair_; ///< Pair of node ids representing the loop.

        // Smart pointers for nodes and points in the "before" and "after" maps.
        std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> before_all_points_;
        std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> before_all_nodes_;
        std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> after_all_points_;
        std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> after_all_nodes_;

        std::unique_ptr<SHFS::Calculater_t> shfs_cal_; ///< SHFS calculator instance.

        // Thresholds stored by node id.
        std::unordered_map<unsigned int, std::unique_ptr<thre_t>> thresholds_;

        // Derotated SH coefficients stored per node.
        std::unordered_map<unsigned int, std::vector<double>> before_derotated_SH_;
        std::unordered_map<unsigned int, std::vector<double>> after_derotated_SH_;

        std::set<unsigned int> failure_candidates_; ///< Set of node ids flagged as failure candidates.

        // Private helper functions.
        void set_SHFSs_both();
        void set_thresholds();
        void derotate_both();
        void select_candidates();
        bool check_freespace();
    };

} // namespace LD

#endif