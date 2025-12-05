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

#ifndef LD_SHFS_H
#define LD_SHFS_H

#include "nodes.h"
#include "points.h"
#include "sh.h"

namespace LD
{
    namespace SHFS
    {

        /**
         * @brief Calculator for Spherical Harmonics Fast Structure representation (SHFS).
         *
         * The Calculater_t class provides functionalities to compute and integrate spherical harmonics
         * features for a node in the graph. It builds a grid map from local 3D points, computes intra- and
         * inter-node coefficients, and finally integrates these into spherical harmonics coefficients that
         * are stored in the node.
         */
        class Calculater_t
        {
        public:
            /**
             * @brief Constructs a new Calculater_t object.
             *
             * @param theta_size Number of divisions for the theta index (must be > 1).
             * @param effective_range The effective range for SHFS computation.
             * @param start The identifier of the start node.
             * @param end The identifier of the end node.
             *
             * @throw std::invalid_argument if theta_size is not greater than 1.
             */
            Calculater_t(int theta_size, double effective_range, unsigned int start, unsigned int end); // 31, 3.0

            /**
             * @brief Destructor.
             */
            ~Calculater_t() = default;

            /**
             * @brief Computes the SHFS for a given node.
             *
             * This method sets up the SHFS by initializing internal data structures, computing the minimum radius,
             * determining intra- and inter-node coefficients, constructing a pixel map from local points, and finally
             * integrating the pixel map to obtain spherical harmonics coefficients.
             *
             * @param node A shared pointer to the node for which SHFS is computed.
             * @param nodes A mapping from node identifiers to shared pointers of nodes.
             * @param points A mapping from point identifiers to shared pointers of points.
             *
             * @throw std::invalid_argument if the provided node pointer is null.
             * @throw std::runtime_error if any internal computation (e.g., lack of local points) fails.
             */
            void set_SHFS(std::shared_ptr<LD::NODE::nodes_t> node, const std::unordered_map<unsigned int, std::shared_ptr<LD::NODE::nodes_t>> &nodes, std::unordered_map<unsigned int, std::shared_ptr<LD::POINT::points_t>> &points);

        private:
            /**
             * @brief Initializes internal data structures for SHFS computation.
             *
             * This method clears any existing local points and grid maps.
             */
            void initialize();

            /**
             * @brief Computes and sets the minimum radius for the node based on available local points.
             *
             * This function is expected to populate the local point set (local_pts_) from the provided points
             * and then compute the minimum radius required for further SHFS computation.
             *
             * @param node A shared pointer to the node.
             * @param points A mapping from point identifiers to shared pointers of points.
             *
             * @throw std::runtime_error if no local points are available.
             */
            void set_minimumradius(std::shared_ptr<LD::NODE::nodes_t> node, std::unordered_map<unsigned int, std::shared_ptr<LD::POINT::points_t>> &points);

            /**
             * @brief Computes the intra-node coefficient for the given node.
             *
             * This method may use node-specific information (such as its current SH coefficients or geometry)
             * to compute a coefficient that reflects internal consistency.
             *
             * @param node A shared pointer to the node.
             */
            void set_Cintra(std::shared_ptr<LD::NODE::nodes_t> node);

            /**
             * @brief Computes the inter-node coefficient by comparing the node to other nodes.
             *
             * This function uses information from the provided nodes map to compute a coefficient that
             * measures consistency or differences between nodes.
             *
             * @param node A shared pointer to the node.
             * @param nodes A mapping from node identifiers to shared pointers of nodes.
             */
            void set_Cinter(std::shared_ptr<LD::NODE::nodes_t> node, const std::unordered_map<unsigned int, std::shared_ptr<LD::NODE::nodes_t>> &nodes);

            /**
             * @brief Constructs the pixel map based on local points and the node's minimum radius.
             *
             * The pixel map (grid_map_) is built using the distribution of local 3D points relative to the node.
             *
             * @param node A shared pointer to the node.
             */
            void construct_pixelmap(std::shared_ptr<LD::NODE::nodes_t> node);

            /**
             * @brief Integrates the pixel map to compute spherical harmonics coefficients.
             *
             * This method performs the integration over the constructed pixel map (grid_map_ and times_map_)
             * and sets the resulting SH coefficients into the node.
             *
             * @param node A shared pointer to the node.
             */
            void integrate_pixelmap(std::shared_ptr<LD::NODE::nodes_t> node);

            // Parameters for SHFS computation.
            int theta_size_;         ///< Number of divisions for theta.
            int phi_size_;           ///< Number of divisions for phi.
            double dp_;              ///< Angular step computed as M_PI / (theta_size_ - 1).
            double effective_range_; ///< Effective range for considering local points.

            std::vector<double> theta_index_; ///< Indices for theta.
            std::vector<double> phi_index_;   ///< Indices for phi.

            std::vector<std::vector<double>> grid_map_;  ///< 2D grid map for SHFS.
            std::vector<std::vector<double>> times_map_; ///< 2D times map for SHFS.

            std::vector<x_vec_t<3>> local_pts_; ///< Local set of 3D points for the node.

            unsigned int start_; ///< Identifier for the start node.
            unsigned int end_;   ///< Identifier for the end node.
        };

    } // namespace SHFS
} // namespace LD

#endif // LD_SHFS_H