"""Spyral InterpSolver for a1954 12Be(p,t)10Be, H2 600 torr (density 6.616e-5 via pressure, see h2_600torr.json).
Reuses Pointcloud/Cluster/Estimation of ~/spyral_be12/workspace (config ~/Spyral/a1954_be12.py).
    solver_be12.py LO HI NPROC PIDJSON
Mesh: triton KE 1-40 MeV (0.2 MeV), polar 5-50 deg (0.5 deg), 1000 steps: 1000x3x195x90x8 = 421 MB per worker.
IC 500-800 = 12Be (same amplitude scale as the ATTPCROOT gate)."""
import sys, multiprocessing
from pathlib import Path
sys.path.insert(0, "/home/yassid/Spyral")
import a1954_be12 as C
from spyral import Pipeline, start_pipeline, PointcloudPhase, ClusterPhase, EstimationPhase, InterpSolverPhase, SolverParameters

def main():
    lo, hi, n, pid = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
    sp = SolverParameters(gas_data_path=Path("/home/yassid/spyral_be12/overnight/h2_600torr.json"), particle_id_filename=pid,
        ic_min_val=500.0, ic_max_val=800.0, n_time_steps=1000, interp_ke_min=1.0, interp_ke_max=40.0, interp_ke_bins=195,
        interp_polar_min=5.0, interp_polar_max=50.0, interp_polar_bins=90, fit_vertex_rho=True, fit_vertex_phi=True,
        fit_azimuthal=True, fit_method="lbfgsb")
    start_pipeline(Pipeline([PointcloudPhase(C.get_params, C.frib_params, C.det_params, C.pad_params), ClusterPhase(C.cluster_params, C.det_params),
        EstimationPhase(C.estimate_params, C.det_params), InterpSolverPhase(sp, C.det_params)], [False, False, False, True],
        Path("/home/yassid/spyral_be12/workspace"), C.trace_path), lo, hi, n)

if __name__ == "__main__":
    multiprocessing.set_start_method("spawn"); main()
