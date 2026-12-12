# Reproducing Cloud 5

The archive is self-contained given Python, NumPy, SciPy and the system patch utility. The reference run used Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. Matplotlib 3.10.8 is optional for the PDF. Start at the extracted root. The commands use paths relative to that directory.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
if test -f TRACES.sha256
then
    sha256sum -c TRACES.sha256
fi
python -I -B prepare.py
python -I -B study/verify.py
python -I -B study/excursion.py
python -I -B study/short_waves.py
python -I -B study/split.py
python -I -B study/recheck.py
python -I -B study/radau.py
python -I -B study/uniform_control.py
python -I -B study/birth.py
python -I -B study/budget.py
python -I -B study/response.py
~~~

The [previous edition](previous/HDBLAST_GAUGE_HEATING_20261212.zip) is bundled unchanged. The preparation step checks its hash, unpacks it to base/ and verifies the inputs. The Zenodo package includes two primary traces and their copies. A Git checkout omits these arrays. Preparation recreates them if needed.

To regenerate the 138 JSON records and the two primary traces, use an output directory that does not exist yet. A full run takes several minutes depending on hardware. Adjust WORKERS to limit concurrency. Each job invokes a fresh Python process. The program applies the local patch to a temporary copy only.

~~~sh
export OPENBLAS_NUM_THREADS=1
WORKERS=4 python -I -B study/replay.py fresh
python -I -B study/verify.py fresh
python -I -B study/response.py all
~~~

The last command repeats the additional 12 finite-response cases at both resolutions and compares them with [response.json](study/response.json). A single case from the main grid can be regenerated with e.g. `python -I -B study/replay.py one primary-0-16384`. Use `python -I -B study/brief.py` to redraw the PDF after verification. PDF metadata can change. A full cold replay using the bundled, unmodified Cloud 4 study is available separately.

~~~sh
export OPENBLAS_NUM_THREADS=1
cd base/research/HDBLAST_GAUGE_HEATING_20261212
python -I -B verify.py all
~~~

## Provenance and data dictionary

- The input [Zenodo ZIP](https://zenodo.org/records/25132061/files/HDBLAST_GAUGE_HEATING_20261212.zip?download=1) had SHA-256 `557731b0bfa8846d8dbe87207081239f09a9506fe4662b1e6575fc9f4309b0a5`. After preparation its extracted contents are in `base/`, including Ricardo Maldonado's [license](LICENSE) and original manifest. See [GitHub revision](https://github.com/maldonado-research/HDblast/commit/6e7a7ef9b1f353a964423a36ce903fad0863358b). Cloud 5 modifies the receiver through [feedback.patch](study/feedback.patch) and supplies new analyses, code, runs and figures outside that directory. No additional downloads are needed.
- All 50 archived manifest entries passed. Each of the 14 earlier groups ran separately through the archived verifier. The ZIP's own embedded prior version can remain compressed. The local experiment plans have hashes for consistency. These are not independent time stamps.
- [cases.csv](study/cases.csv) contains one row per launch and resolution in the main wave and instantaneous current grid. Times in the pulse are absolute receiver times. The columns t, phi, u, H, wave, drained and bias_minimum refer to the recorded arrival stop, either reversal or comparison cut. first_energy_time is the first crossing by total wave plus reservoir growth above the redshifting seed. The planned drain condition instead checks the reservoir alone at the cut. continuous records the first outcome with no switch. A blank hypothetical_plasma indicates no thermal run. The primary energy test is defined in [plan.md](study/plan.md).
- [timing.csv](study/timing.csv) lists the 16,384-step delay comparisons. Each pulse has 8 grid tests, 10 bisections and 2 repeated endpoint checks at tighter settings. The JSON files also retain the 8,192-step runs. In these records thermal event times start at each assumed switch. The intervals are examples chosen after exploring the current grid. The two final checks per pulse repeat previous delays.
- Each [raw](raw/) JSON contains its parameters, events and diagnostics. For undamped cases, spectrum lists densities in increasing harmonic order. For current cases it lists the wave first, then the drained density. The .npz files hold the two 16,384-step primary traces. Use t for the full bracketed signed j input and trace_t for the other plotted histories, which end at the interpolated reversal. Copies under study/ feed the independent receiver replay and PDF.

## Verification and limitations

- Cloud 5 includes 28 lossless cases, 30 primary current cases and four additional current seed checks at both 4,096 and 8,192 steps. Ten selected calculations ran at 16,384. Four timing files cover both pulses and two resolutions. The total of 138 JSON files is a record count. It includes repeated calculations. A complete fresh run reproduced all JSON and NPZ outputs byte for byte on the reference host.
- Four 4,096-step runs exceeded the 0.0001 reporting tolerance for at least one ledger. These were both pulses with n = 3 through 6 and both at K = 10,000. We kept them and repeated them at 8,192 and 16,384 steps. All reporting-resolution cases passed. The largest ledger residual from 8,192 steps upwards was below 2.16 × 10⁻⁵ in archived units. The largest independent radial residual at 8,192 steps or higher was below 1.39 × 10⁻⁶. All categorical outcomes matched. See [summary.json](study/summary.json).
- Across the ordinary parameter grid, changes in first target, cut, reversal or crest times were below 1.58 × 10⁻⁸. Changes in corresponding thermal event times were below 7.03 × 10⁻⁶. Reprojecting H instead of mass and tightening the thermal solver at the two selected current strengths preserved labels. The separate adaptive delay experiment near the change of outcome had event shifts as large as 0.00248, largest in the time to exit the shoulder. The reported brackets were identical. Near-boundary event durations should not be treated as precise predictions.
- [recheck.py](study/recheck.py) uses DOP853 with shifted momentum, independently implementing the receiver equations with saved incident inputs. It checks the first two primary trajectories. It does not recompute the gap or emitter. [radau.py](study/radau.py) tests 12 selected timing cases with the archived direct-density Radau solver from each supplied handoff state. All early event labels agree. Maximum time difference was below 4.81 × 10⁻¹⁰ and maximum residual below 2.13 × 10⁻¹³. Neither replay independently verifies late expansion. The arithmetic certificates prove implications from specified bounds. No solver error enclosure or observational fit is claimed.
