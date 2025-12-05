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

#include "io.h"

namespace LD
{

    graph_io::graph_io()
    {
        // Constructor: No special initialization needed.
    }

    graph_io::~graph_io()
    {
        // Destructor: Resources are automatically managed.
    }

    void graph_io::load_msgpack(const std::string &path, std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> &nodes, std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> &points)
    {
        std::ifstream file(path, std::ios::binary);
        if (!file.is_open())
        {
            throw std::runtime_error("load_msgpack: Failed to open file: " + path);
        }

        transform_json(path);
        loadNodes(nodes);
        loadPoints(points);
    }

    void graph_io::load_json(const nlohmann::json &json, std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> &nodes, std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> &points)
    {
        json_ = json;
        loadNodes(nodes);
        loadPoints(points);
    }

    void graph_io::transform_json(const std::string &path)
    {
        std::ifstream ifs(path, std::ios::in | std::ios::binary);
        if (!ifs.is_open())
        {
            std::cout << "cannot load the file at " << path << std::endl;
            throw std::runtime_error("cannot load the file at " + path);
        }
        json_ = nlohmann::json::from_msgpack(ifs);
        ifs.close();
    }

    void graph_io::loadNodes(std::unordered_map<unsigned int, std::shared_ptr<NODE::nodes_t>> &dst)
    {
        if (!json_.contains("nodes"))
        {
            throw std::runtime_error("loadNodes: JSON does not contain 'nodes' key.");
        }
        auto nodes = json_.at("nodes");
        for (const auto &item : nodes.items())
        {
            const auto val = item.value();
            auto n = std::make_shared<NODE::nodes_t>();
            NODE::from_json(val, *n);
            dst[n->get_id()] = n;
        }
    }

    void graph_io::loadPoints(std::unordered_map<unsigned int, std::shared_ptr<POINT::points_t>> &dst)
    {
        if (!json_.contains("points"))
        {
            throw std::runtime_error("loadPoints: JSON does not contain 'points' key.");
        }
        auto points = json_.at("points");
        for (const auto &item : points.items())
        {
            const auto val = item.value();
            auto p = std::make_shared<POINT::points_t>();
            POINT::from_json(val, *p);
            dst[p->get_id()] = p;
        }
    }

} // namespace LD