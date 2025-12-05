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

#ifndef LD_IO_H
#define LD_IO_H

#include "type.h"
#include "points.h"
#include "nodes.h"
#include <fstream>

namespace LD
{

    /**
     * @brief Handles loading of map data from msgpack or JSON files.
     *
     * The graph_io class is responsible for reading in the necessary map data for
     * FailureDetector_t, including nodes and points information. It supports both msgpack
     * file formats and JSON.
     */
    class graph_io
    {
    public:
        /**
         * @brief Constructs a new graph_io object.
         */
        graph_io();

        /**
         * @brief Destructor.
         */
        ~graph_io();

        /**
         * @brief Loads map data from a msgpack file.
         *
         * @param path The file path to the msgpack file.
         * @param nodes Output container for nodes (as shared pointers).
         * @param points Output container for points (as shared pointers).
         *
         * @throw std::runtime_error if file cannot be opened or data parsing fails.
         */
        void load_msgpack(const std::string &path, std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> &nodes, std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> &points);

        /**
         * @brief Loads map data from a JSON object.
         *
         * @param json The JSON object containing the map data.
         * @param nodes Output container for nodes (as shared pointers).
         * @param points Output container for points (as shared pointers).
         *
         * @throw std::runtime_error if data parsing fails.
         */
        void load_json(const nlohmann::json &json, std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> &nodes, std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> &points);

    private:
        /**
         * @brief Transforms msgpack data to a JSON object.
         *
         * @param path The file path of the msgpack file.
         *
         * @throw std::runtime_error if the file cannot be opened or parsing fails.
         */
        void transform_json(const std::string &path);

        /**
         * @brief Loads point data from the internal JSON object.
         *
         * @param dst Output container for points (as shared pointers).
         *
         * @throw std::runtime_error if the JSON does not contain the expected key.
         */
        void loadPoints(std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> &dst);

        /**
         * @brief Loads node data from the internal JSON object.
         *
         * @param dst Output container for nodes (as shared pointers).
         *
         * @throw std::runtime_error if the JSON does not contain the expected key.
         */
        void loadNodes(std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> &dst);

        nlohmann::json json_; ///< Internal JSON object storing parsed data.
    };

} // namespace LD

#endif // LD_IO_H