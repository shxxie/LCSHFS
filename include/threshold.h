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

#ifndef LD_THRE_H
#define LD_THRE_H

#include "type.h"
#include "nodes.h"
#include "sh.h"

namespace LD
{

    /**
     * @brief Represents threshold values used in loop failure detection.
     *
     * The thre_t class encapsulates threshold values such as radius (r_),
     * spherical harmonics difference (sh_), and orientation threshold (o_) used for
     * evaluating the loop closing quality.
     */
    class thre_t
    {
    public:
        /**
         * @brief Constructs a thre_t object with default threshold values.
         */
        thre_t();

        /**
         * @brief Destructor.
         */
        ~thre_t() = default;

        /**
         * @brief Sets the threshold values based on a given node.
         *
         * This function calculates thresholds using the node identified by 'id' from the provided nodes map
         * and the specified SH order. The calculation logic should be adapted as needed by the algorithm.
         *
         * @param id The identifier of the node for which thresholds are computed.
         * @param nodes A mapping from node IDs to nodes (using smart pointers).
         * @param order The SH order (THREE or FOUR) used to determine thresholds.
         *
         * @throw std::invalid_argument if the node with the given id is not found.
         */
        void set_threshold(unsigned int id, const std::unordered_map<unsigned int, std::shared_ptr<LD::NODE::nodes_t>> &nodes, LD::ORDER_NUM order);

        /**
         * @brief Gets the radius threshold.
         * @return double The radius threshold.
         */
        double get_r() const;

        /**
         * @brief Gets the SH difference threshold.
         * @return double The SH threshold.
         */
        double get_sh() const;

        /**
         * @brief Gets the orientation threshold.
         * @return double The orientation threshold.
         */
        double get_o() const;

    private:
        double r_;  ///< Radius threshold.
        double sh_; ///< SH difference threshold.
        double o_;  ///< Orientation threshold.
    };

} // namespace LD

#endif // LD_THRE_H