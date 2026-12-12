# Timing window and angular orders to test

12 December 2026. Extension to [the tensor test at 861c290](https://github.com/maldonado-research/HDblast/tree/861c29080bc48aaf7b549f93a4f3991f1bf32027/research/HDBLAST_TENSOR_ECHO_20261212/).

At orders 1000, 1024 and 1048 the original null-ray runs have positive amplitude and opposite rate signs throughout receiver times 0.01375 times [0.99, 1.01]. This window was examined after the original pilot. The sign of the whole-sphere norm rate also survives in those runs when the Euclidean norm of source weights at orders 2 and 256 combined is up to 0.29 times that in these three fine patterns.

Before inspecting the other 46 orders, extend the prediction to **every integer order from 1000 through 1048**. Keep the exact launch, drive and two material laws from the tensor test. Use the null-ray solver with 2048 and 4096 steps. On the entire closed window, require positive amplitudes, negative rates with the fixed end and positive rates with the free end. Also test whether the 0.29 sufficient ratio still works with this broader set of fine patterns. Bound the products conservatively using separate extrema of the interpolated amplitudes and rates. Include endpoints and internal extrema of the piecewise cubic Hermite representation.

Report failures or disagreements between resolutions. The 46 additional angular orders are nearby deterministic tests. They are not independent observations. This extension does not cover different source histories at different angular orders.
