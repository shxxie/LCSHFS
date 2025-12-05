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

#ifndef LD_NODES_H
#define LD_NODES_H

#include "type.h"

namespace LD
{
    namespace NODE
    {

        /**
         * @brief Represents a node in the graph used for loop closing.
         *
         * The nodes_t class encapsulates transformation data, connectivity information,
         * and additional parameters (such as spherical harmonics coefficients) related to a node.
         */
        class nodes_t
        {
        public:
            /**
             * @brief Constructs a new nodes_t object.
             *
             * @param rot A vector representing the rotation (e.g., quaternion or rotation vector).
             * @param trans A vector representing the translation.
             * @param edges A vector of identifiers for connected nodes.
             * @param leaves A vector of identifiers for related points.
             *
             * @throw std::invalid_argument if rotation or translation vectors are empty.
             */
            explicit nodes_t(const std::vector<double> &rot, const std::vector<double> &trans, const std::vector<unsigned int> &edges, const std::vector<unsigned int> &leaves);

            /**
             * @brief Copy constructor.
             *
             * @param n The node to copy from.
             */
            nodes_t(const nodes_t &n);

            /**
             * @brief Default constructor.
             */
            nodes_t() = default;

            /**
             * @brief Destructor.
             */
            ~nodes_t() = default;

            /**
             * @brief Sets the local-to-world rotation.
             *
             * @param rot A vector representing the rotation.
             *
             * @throw std::invalid_argument if the rotation vector is empty.
             */
            void set_rotation(const std::vector<double> &rot);

            /**
             * @brief Sets the local-to-world translation.
             *
             * @param trans A vector representing the translation.
             *
             * @throw std::invalid_argument if the translation vector is empty.
             */
            void set_translation(const std::vector<double> &trans);

            /**
             * @brief Retrieves the local-to-world transformation matrix.
             *
             * @return rc_matrix_t<4,4> A 4x4 transformation matrix.
             */
            rc_matrix_t<4, 4> get_local2world() const;

            /**
             * @brief Retrieves the world-to-local transformation matrix.
             *
             * @return rc_matrix_t<4,4> A 4x4 transformation matrix.
             */
            rc_matrix_t<4, 4> get_world2local() const;

            /**
             * @brief Retrieves the rotation matrix (3x3) from the local-to-world transformation.
             *
             * @return rc_matrix_t<3,3> A 3x3 rotation matrix.
             *
             * @throw std::runtime_error if the rotation vector size is unsupported.
             */
            rc_matrix_t<3, 3> get_rotation() const;

            /**
             * @brief Retrieves the translation vector (3-dimensional).
             *
             * @return x_vec_t<3> The translation vector.
             *
             * @throw std::runtime_error if the translation vector is too small.
             */
            x_vec_t<3> get_translation() const;

            /**
             * @brief Adds a connection (edge) to another node.
             *
             * @param edge The identifier of the connected node.
             */
            void insert_edge(const unsigned int edge);

            /**
             * @brief Adds a related point (leaf) identifier.
             *
             * @param leaf The identifier of the related 3D point.
             */
            void insert_leaf(const unsigned int leaf);

            /**
             * @brief Returns all connected node identifiers.
             *
             * @return std::vector<unsigned int> A vector containing the connected node IDs.
             */
            std::vector<unsigned int> get_edges() const;

            /**
             * @brief Returns the top N connected node identifiers.
             *
             * @param numbers The number of nodes to return.
             * @return std::vector<unsigned int> A vector of the first N connected node IDs.
             *
             * @throw std::invalid_argument if numbers is negative.
             */
            std::vector<unsigned int> get_edges(int numbers) const;

            /**
             * @brief Returns all related leaf (point) identifiers.
             *
             * @return std::vector<unsigned int> A vector of related point IDs.
             */
            std::vector<unsigned int> get_leafpoints() const;

            /**
             * @brief Retrieves the parent node identifier.
             *
             * @return unsigned int The parent node's ID.
             */
            unsigned int get_parent() const;

            /**
             * @brief Sets the spherical harmonics (SH) coefficients.
             *
             * @param sh A vector of SH coefficients.
             */
            void set_sh(const std::vector<double> &sh);

            /**
             * @brief Retrieves the first 9 SH coefficients (orders 0 to 2).
             *
             * @return x_vec_t<9> A 9-dimensional vector.
             *
             * @throw std::runtime_error if there are fewer than 9 coefficients.
             */
            x_vec_t<9> get_sh9() const;

            /**
             * @brief Retrieves the first 16 SH coefficients (orders 0 to 3).
             *
             * @return x_vec_t<16> A 16-dimensional vector.
             *
             * @throw std::runtime_error if there are fewer than 16 coefficients.
             */
            x_vec_t<16> get_sh16() const;

            /**
             * @brief Sets the minimum radius used in SHFS computations.
             *
             * @param r The minimum radius.
             */
            void set_rmin(const double r);

            /**
             * @brief Retrieves the minimum radius used in SHFS.
             *
             * @return double The minimum radius.
             */
            double get_rmin() const;

            /**
             * @brief Sets the orientation vector used in SHFS.
             *
             * @param o A 3-dimensional vector representing orientation.
             */
            void set_orient(const x_vec_t<3> o);

            /**
             * @brief Retrieves the orientation vector used in SHFS.
             *
             * @return x_vec_t<3> A 3-dimensional orientation vector.
             *
             * @throw std::runtime_error if the orientation vector is not set.
             */
            x_vec_t<3> get_orient() const;

            /**
             * @brief Retrieves the node identifier.
             *
             * @return unsigned int The node ID.
             */
            unsigned int get_id() const;

        private:
            unsigned int id_;                  ///< Unique node identifier.
            std::vector<double> rotation_;     ///< Rotation (e.g., quaternion or rotation vector).
            std::vector<double> translation_;  ///< Translation vector.
            std::vector<unsigned int> edges_;  ///< Connected node IDs.
            std::vector<unsigned int> leaves_; ///< Related 3D point IDs.
            unsigned int parent_;              ///< Parent node ID.
            double r_min_;                     ///< Minimum radius for SHFS.
            std::vector<double> sh_;           ///< Spherical harmonics coefficients.
            std::vector<double> orient_;       ///< Orientation vector for SHFS.

            // Allow JSON serialization functions to access private members.
            friend void to_json(nlohmann::json &j, const nodes_t &n);
            friend void from_json(const nlohmann::json &j, nodes_t &n);
        };

        // JSON serialization functions for nodes_t.
        void to_json(nlohmann::json &j, const nodes_t &n);
        void from_json(const nlohmann::json &j, nodes_t &n);

    } // namespace NODE
} // namespace LD

#endif // LD_NODES_H