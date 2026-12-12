# Reproducing the quantum pulse study

Use Python 3.12.14 with NumPy 2.3.5, SciPy 1.17.0 and the system patch utility. The optional chart generator uses Matplotlib 3.10.8. The checked archive is self-contained apart from those dependencies. Start in the directory containing this file.

~~~sh
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
python -I -B verify.py
~~~

The driver checks the manifest before running the four groups below. To run only one group, append its name to the command. Each calculation runs in a fresh Python process. Allow several minutes for a full replay.

| Group | What runs |
|---|---|
| energy | [Basic bounds](bound.py), [integral enclosures](enclosure.py), [unique crossing](unique.py), [both energy and number integrals](spectrum.py), [independent spinor integration](dirac.py) |
| feedback | [Coupled field and mode evolution](feedback.py), 14 runs including controls and a separate small-grid spinor comparison |
| history | [Earlier inputs](prepare.py) and [two interpolated histories](window.py), two resolutions, two switches and five modes |
| field | Earlier inputs and [60 field checks](field/field_check.py) across 30 settings and two resolutions |

The [previous ZIP](previous/HDBLAST_WAVE_CURRENT_20261212.zip) has SHA-256 fea434f8df6fc1252a2f402bb9450850cf53db87e2c424aa7cf6f6196cb9fe1e. It is the original download from [Zenodo 25134675](https://zenodo.org/records/25134675/files/HDBLAST_WAVE_CURRENT_20261212.zip?download=1). The preparation step checks it, extracts it to base/ and runs its own preparation. Shell code is patched only in temporary copies. Each group using the shell prepares its inputs automatically. Use separate working directories for concurrent runs.

Run the following to regenerate the illustrated summary from the archived results. PDF metadata may differ.

~~~sh
python -I -B brief.py
~~~

[spectrum.json](spectrum.json) gives the number of pairs per volume in units of the cube of the quantum frequency. The energy columns use the peak field energy density as unit. [feedback.json](feedback.json) uses twice that energy unit. The held pulse in the finite model ends at a finite observation time. The full spectrum refers to the asymptotic outgoing state. See [dirac.json](dirac.json), [window.json](window.json) and [field records](field/field_check.json) for mode checks and shell diagnostics. The comparison tolerances in the scripts allow numerical roundoff across systems. The integer certificates establish implications from the equations and specified constants. They do not verify that a field of this shape occurs in a cosmological setting.
