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

#include "type.h"
#include "algo.h"
#include "nlohmann/json.hpp"

/**
 * @brief Main entry point for the loop failure detection application.
 *
 * Usage:
 *   <executable> <order> <before_file> <after_file> <start> <end>
 * where:
 *   - <order>: Integer value corresponding to the SH order (e.g., 0 for THREE, 1 for FOUR)
 *   - <before_file>: File path to the "before" map data.
 *   - <after_file>: File path to the "after" map data.
 *   - <start>: Start node identifier.
 *   - <end>: End node identifier.
 *
 * @param argc Number of command-line arguments.
 * @param argv Array of command-line arguments.
 * @return int 0 on success, non-zero on error.
 */
int main(int argc, char *argv[])
{
    try
    {
        // Mode 1: No command-line arguments. Read tests from config.json.
        if (argc == 1)
        {
            std::ifstream config_file("../config.json");
            if (!config_file.is_open())
            {
                std::cerr << "Error: config.json not found in the current directory." << std::endl;
                return 1;
            }
            nlohmann::json config;
            config_file >> config;

            if (!config.contains("tests"))
            {
                std::cerr << "Error: config.json does not contain the 'tests' key." << std::endl;
                return 1;
            }
            const auto &tests = config.at("tests");
            if (!tests.is_array())
            {
                std::cerr << "Error: 'tests' should be an array in config.json." << std::endl;
                return 1;
            }

            // Iterate over each test configuration.
            for (const auto &test : tests)
            {
                int orderInt = test.at("order").get<int>();
                if (orderInt != LD::THREE && orderInt != LD::FOUR)
                {
                    std::cerr << "Error: Invalid 'order' in test configuration. Must be "
                              << LD::THREE << " (THREE) or " << LD::FOUR << " (FOUR)." << std::endl;
                    continue;
                }
                LD::ORDER_NUM order = static_cast<LD::ORDER_NUM>(orderInt);
                std::string before_path = test.at("before_file").get<std::string>();
                std::string after_path = test.at("after_file").get<std::string>();
                unsigned int startId = test.at("start").get<unsigned int>();
                unsigned int endId = test.at("end").get<unsigned int>();

                // Create a FailureDetector_t instance with the current test configuration.
                LD::FailureDetector_t detector(order, before_path, after_path, startId, endId);
                bool result = detector.check();
                std::cout << "Test (" << before_path << ", " << after_path << ") with nodes "
                          << startId << " - " << endId << std::endl;
                std::cout << " result: " << (result ? "correct" : "incorrect") << std::endl;
                std::cout << "----------------------------------------" << std::endl;
                std::cout << std::endl;
            }
            return 0;
        }
        // Mode 2: Command-line arguments provided. Run a single test.
        else if (argc >= 6)
        {
            int orderInt = std::stoi(argv[1]);
            if (orderInt != LD::THREE && orderInt != LD::FOUR)
            {
                std::cerr << "Error: order must be either " << LD::THREE
                          << " (THREE) or " << LD::FOUR << " (FOUR)" << std::endl;
                return 1;
            }
            LD::ORDER_NUM order = static_cast<LD::ORDER_NUM>(orderInt);
            std::string before_path = argv[2];
            std::string after_path = argv[3];
            unsigned int startId = static_cast<unsigned int>(std::stoul(argv[4]));
            unsigned int endId = static_cast<unsigned int>(std::stoul(argv[5]));

            LD::FailureDetector_t detector(order, before_path, after_path, startId, endId);
            bool result = detector.check();
            std::cout << "Test result: " << (result ? "correct" : "incorrect") << std::endl;
            return result ? 0 : 1;
        }
        // Not enough arguments.
        else
        {
            std::cerr << "Usage:" << std::endl;
            std::cerr << "  " << argv[0] << " <order> <before_file> <after_file> <start> <end>" << std::endl;
            std::cerr << "Or, run without arguments to use config.json" << std::endl;
            return 1;
        }
    }
    catch (const std::exception &ex)
    {
        std::cerr << "Exception encountered: " << ex.what() << std::endl;
        return 1;
    }
}