// The GPU as a Device of core/run.h.
#pragma once
#include "../core/run.h"
std::unique_ptr<Device> make_gpu_device(Solver<float>& host);
