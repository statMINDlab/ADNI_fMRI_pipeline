import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "s8_final_qc"))
from finalize_inclusion import slice_timing_status  # noqa: E402


def _write(root, sub, ses, name, payload):
    d = root / sub / ses / "func"
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(json.dumps(payload))


def test_slice_timing_status(tmp_path):
    _write(tmp_path, "sub-A", "ses-M000", "sub-A_ses-M000_task-rest_space-T1w_desc-preproc_bold.json",
           {"SliceTimingCorrected": True})
    _write(tmp_path, "sub-B", "ses-M000", "sub-B_ses-M000_task-rest_space-T1w_desc-preproc_bold.json",
           {"SliceTimingCorrected": False})
    _write(tmp_path, "sub-C", "ses-M000", "sub-C_ses-M000_task-rest_space-T1w_desc-preproc_bold.json", {})
    _write(tmp_path, "sub-D", "ses-M000", "sub-D_ses-M000_task-rest_space-T1w_desc-preproc_bold.json",
           {"SliceTimingCorrected": True})
    _write(tmp_path, "sub-D", "ses-M000", "sub-D_ses-M000_task-rest_space-MNI_desc-preproc_bold.json",
           {"SliceTimingCorrected": False})
    assert slice_timing_status(tmp_path, "sub-A", "ses-M000") is True
    assert slice_timing_status(tmp_path, "sub-B", "ses-M000") is False
    assert slice_timing_status(tmp_path, "sub-C", "ses-M000") is None
    assert slice_timing_status(tmp_path, "sub-D", "ses-M000") is False
    assert slice_timing_status(tmp_path, "sub-E", "ses-M000") is None
