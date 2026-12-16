#pragma once
#include <memory>

#include "host_device_buffer.h"
#include "water_boundary_force.h"
class CudaWaterBoundaryForce : public WaterBoundaryForce {
public:
    void calc(Context& ctx, int iteration) override;
    void sync_for_output(Context& ctx) override;

private:
    void calc_radix(Context& ctx);
    void calc_polx(Context& ctx, int iteration);

    // Theta of every water in list_sh order: [shell * n_max_inshell + position]. GPU only.
    std::unique_ptr<HostDeviceBuffer<double>> shell_theta_;
};
