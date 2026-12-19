#pragma once

#include "qforge/types.hpp"

#include <string>

namespace qforge {

struct LiveServerConfig {
    std::string report_dir = "report";
    int start_port = 8765;
    int max_port_tries = 11;
    bool use_cuda = false;
    bool open_browser = false;
};

// Starts the zero-dependency localhost-only (127.0.0.1) HTTP/1.1 + JSON server
// backed directly by QForge's real C++20 Kronecker, Stride, and CUDA engines.
// Returns 0 on clean shutdown, non-zero if binding failed.
int run_live_server(const HardwareInfo& hw, const LiveServerConfig& cfg);

} // namespace qforge
