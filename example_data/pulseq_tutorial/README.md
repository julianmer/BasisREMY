# Pulseq tutorial PRESS

`06_PRESS_center.seq` and `06_PRESS_center.dat` (Siemens TWIX of the same scan, 2.89 T phantom)
from the Pulseq tutorials, step 6 of "01_from_FID_to_PRESS":
https://github.com/pulseq/tutorials/tree/main/01_from_FID_to_PRESS

Licence: CC0-1.0 (https://github.com/pulseq/tutorials/blob/main/LICENSE).

Used by `tests/core/test_pulseq.py` to check the Pulseq reader against the measurement: the echo
position predicted from the RF centres of the `.seq` file against the echo in the raw data.
