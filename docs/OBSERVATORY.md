# BlackHoleSim test observatory

On this laptop, double-click **Observatory.cmd** at the root of the repository. The first proposed trial evolves two magnetised tori at 48x32 up to one eighth of an orbit. Click **Run**. The curves, the map and the counters come from the executables of the selected CPU build.

The application uses Python 3, Tk and CTest. All processing happens on the machine. It discovers the tests through `ctest --show-only=json-v1` and launches the selection with `ctest -j 1 -V`. Sequential mode makes it possible to follow one simulation at a time and read its verdict. The four long S7 presets use directly the same executable as CTest with the arguments shown in their label. The build path, the launched command and its exit code are available in the application or its export.

![Observatory during an evolution of the magnetised torus on a grid of 96 x 64 cells](OBSERVATORY_PREVIEW.png)

## Reading the window

| View | Use |
|---|---|
| Campaign | Choose the whole suite, a single test or a long variant. The left column shows the trials pending, running, passed, failed and interrupted. Selecting a row allows the result to be reviewed while the suite continues. "Follow the active test" returns to the running simulation. |
| Evolution | Choose a quantity and a grid. Hover over a point to read the value. Physical time, wall time and resolution appear separately. After two distinct physical times, the estimate of the remaining time uses the rate measured on the current grid. The regional series share one axis, with one colour per region. |
| S7 torus map | Show the nominal density or the cumulative thermal floors and repairs per cell. Radius increases to the right and θ downwards. The display grid samples at most 64x42 centres. The averages and counters use the whole physical grid. Both palettes have a fixed logarithmic scale so that the same colour keeps its meaning during the simulation. |
| Measurements | Search for a label, the technical name of a variable or a region. Double-click a quantity to plot the corresponding observations. The mean densities and pressures of the torus use the proper volume. The RMS field uses the three orthonormal components. The paired deviations compare the two policies at the same instant. |
| Checks | Read the assertions published by the tests, the first correction counters observed and the thresholds of the S7 torus. A threshold crossed during the computation remains an intermediate observation. The final verdict is that of the executable and of CTest. A successful counter-test indicates that the deliberate defect was indeed detected. |
| Log | Read the order in which the data was emitted and the original numerical tables. Each map line is condensed to its dimensions in this view. "Export the log" records the outputs of the whole selection, including the complete maps and the intermediate measurements. Export before changing campaign in order to keep a trace of the previous one. |

## Data cadence

- **S7 torus**: the diagnostics use the accepted CFL steps and the checkpoints of the trial. The observatory publishes a measurement after about 0.5 s of wall time, or at the next checkpoint, with both variants synchronised. The cadence varies with the time of one step and the cost of the measurements. The maps and averages add CPU work. The duration measured with the interface includes that cost.
- **Bondi-Michel**: one point every 25 time units M. **S4 hydrodynamic torus**: one point at each existing check of the pressure maximum, normally every quarter orbit. **S5 induction**: sixteen samples per evolution of the oblique profile. **MRI column**: five measurements per resolution and per seed. The growing mode can be compared with its analytic prediction.
- **Other checks**: lines, test cases and budgets appear as soon as they are emitted. The named numerical quantities can be consulted in order of publication. The positional tables and the textual assertions are kept in the log. A missing measurement stays empty. The application generates no fictitious intermediate point.

## Build and manual launch

Use the Release CPU configuration and the build commands of the [S5-S7 campaign](S5_S7_VALIDATION.md). **Rebuild the executables** after adding the telemetry. The observatory enables `BHSIM_LIVE` only in the processes it launches. On Windows it adds the HDF5 DLL folder to the PATH of the tests if `HDF5_ROOT` is set in CMake. The Python environment on this laptop contains Tk. The graphical dependencies are limited to the standard library.

~~~powershell
python tools/observatory/app.py --build build/mhd-cpu
~~~

The **Stop** button interrupts the campaign of that window and its computation process. Closing a window during a trial performs the same stop. To monitor a trial, start it from the observatory. A test launched in a separate terminal keeps its own outputs. The scientific results and the meaning of the columns are detailed in the [measurement guide](GRMHD_MEASUREMENT_GUIDE.md).

Each campaign also leaves a timestamped log in `build/mhd-cpu/observatory/`, with the command, the measurements and the state changes. The map lines contain the density values and the counters of every displayed sample. Hovering over the map allows them to be read directly. To start the magnetised driver immediately, or to check the live transmission, the stop and the identity of the driver results with and without telemetry:

~~~powershell
python tools/observatory/app.py --run grmhd_s7_loop_smoke
python tools/observatory/test_live.py -v
~~~
