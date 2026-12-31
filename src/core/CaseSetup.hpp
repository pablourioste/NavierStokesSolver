#pragma once
#include "mesh/Grid.hpp"
#include <string>
#include <vector>

// Everything a run needs, read from mesh.json and run.json (written by "ns").
struct CaseSetup {
    // Physics and numerics
    double nu = 1.0, rho = 1.0;
    double U = 1.0, L = 1.0;          // reference velocity and length
    bool   energy = false;
    double alpha = 1.0;               // thermal diffusivity
    double buoyancy = 0.0;            // vertical acceleration per unit temperature
    double T_initial = 0.5;
    double T_reference = 0.0;         // no buoyancy at this temperature
    double dt = 0.0;
    long   max_steps = 0;
    double steady_tol = 0.0;
    std::string pressure_solver = "mic";
    // Fields saved along the way. frame_interval 0 spreads at most max_frames
    // evenly over however long the run lasts; max_frames 0 saves none.
    int    max_frames = 0;
    double frame_interval = 0.0, frame_start = 0.0;
    int pressure_iteration_cap = 0;   // cg and pcg only; 0: max(200, 5 sqrt(cells))
    std::vector<std::string> monitors;

    // Geometry
    double depth = 0.1;
    std::vector<std::string> solids;  // solids[k-1] has solid_id k
    struct Patch { std::string name, side; int first, last; };
    std::vector<Patch> patches;
    GridData pMesh, uMesh, vMesh;

    bool has_outlet = false;
    int  first_fluid_cell = 0;
};

// Throws std::runtime_error with a readable message on any invalid input.
CaseSetup load_case(const std::string& run_dir);
