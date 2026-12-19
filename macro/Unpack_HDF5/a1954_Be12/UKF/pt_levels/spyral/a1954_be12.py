"""Spyral for a1954 12Be(p,t)10Be, H2 600 torr: Pointcloud -> Cluster -> Estimation (solver later, needs a gate).

    ~/Spyral/venv/bin/python ~/Spyral/a1954_be12.py RUN_MIN RUN_MAX [NPROC] [WORKSPACE]

z CALIBRATION = ATTPC.a1954_Be12.par exactly. ATTPCROOT (AtPSA::CalculateZGeo): z_digi = 1000 - (300 - tb)*320 ns*1.0 cm/us,
so vz_lab = 1000 - z_digi = 3.2 mm * (300 - tb). Spyral: z = (window - tb)/(window - mm)*L. Hence window = 300,
L = 1000 and mm = 300 - 1000/3.2 = -12.5 (only the difference enters). NOT the a1975 numbers (560/10/971.7/6.25 MHz).
With this, Spyral's z is directly the vz_lab of the UKF/GENFIT fits.

IC: 12Be = amplitude 500-800 (ATTPCROOT adopted), peak near FRIB TB 1132; the gate there is TB 1050-1250, so the
delay is 1050 here. Species selection is left to the analysis. dE/dx scale is NOT ATTPCROOT's: redraw the gate.
polar: theta_lab = 180 - polar must be CHECKED on the output, not assumed.
"""
import multiprocessing, sys
from pathlib import Path
from spyral import (Pipeline, start_pipeline, PointcloudPhase, ClusterPhase, EstimationPhase, PadParameters,
                    GetParameters, FribParameters, DetectorParameters, ClusterParameters, OverlapJoinParameters,
                    EstimateParameters, DEFAULT_MAP)
from spyral.core.config import HdbscanParameters

trace_path = Path("/mnt/h/a1954_remerged")
pad_params = PadParameters(pad_geometry_path=DEFAULT_MAP, pad_time_path=DEFAULT_MAP, pad_scale_path=DEFAULT_MAP)
get_params = GetParameters(baseline_window_scale=20.0, peak_separation=50.0, peak_prominence=20.0,
                           peak_max_width=50.0, peak_threshold=40.0)
frib_params = FribParameters(baseline_window_scale=100.0, peak_separation=50.0, peak_prominence=20.0,
                             peak_max_width=500.0, peak_threshold=100.0, ic_delay_time_bucket=1050, ic_multiplicity=1)
det_params = DetectorParameters(magnetic_field=2.85, electric_field=45000.0, detector_length=1000.0,
                                beam_region_radius=25.0, micromegas_time_bucket=-12.5, window_time_bucket=300.0,
                                get_frequency=3.125, garfield_file_path=Path("invalid.txt"),
                                do_garfield_correction=False)
cluster_params = ClusterParameters(
    min_cloud_size=50,
    hdbscan_parameters=HdbscanParameters(min_points=3, min_size_scale_factor=0.05, min_size_lower_cutoff=10,
                                         cluster_selection_epsilon=10.0),
    tripclust_parameters=None,
    overlap_join=OverlapJoinParameters(circle_overlap_ratio=0.25, min_cluster_size_join=15),
    continuity_join=None, direction_threshold=0.5, outlier_scale_factor=0.05)
estimate_params = EstimateParameters(min_total_trajectory_points=20, smoothing_factor=100.0)

def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    ws = Path(sys.argv[4] if len(sys.argv) > 4 else "/home/yassid/spyral_be12/workspace")
    ws.mkdir(parents=True, exist_ok=True)
    start_pipeline(Pipeline([PointcloudPhase(get_params, frib_params, det_params, pad_params),
                             ClusterPhase(cluster_params, det_params), EstimationPhase(estimate_params, det_params)],
                            [True, True, True], ws, trace_path), lo, hi, n)

if __name__ == "__main__":
    multiprocessing.set_start_method("spawn")
    main()
