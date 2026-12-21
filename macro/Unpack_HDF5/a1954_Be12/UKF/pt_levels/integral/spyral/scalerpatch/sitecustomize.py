# Loaded by every Python process when PYTHONPATH includes this folder (also the spawned Spyral workers).
# Runs 142 and 143 have a scaler entry with 1 word instead of the full map. Spyral raises IndexError at the end of
# Pointcloud and the run stops. Scalers are not used in this analysis, so a malformed scaler event is skipped.
import sys
try:
    from spyral.trace import frib_scalers as _fs
    _orig = _fs.FribScalers.load_scalers
    def _safe(self, event_number, dataset):
        if dataset.shape == () or len(dataset) <= max(self.scaler_map.values()):
            print(f"skip malformed scaler event {event_number} (shape {dataset.shape})", file=sys.stderr)
            return
        _orig(self, event_number, dataset)
    _fs.FribScalers.load_scalers = _safe
except Exception as e:
    print(f"scalerpatch not applied: {e}", file=sys.stderr)
