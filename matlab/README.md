# MATLAB toolkit

**Status (2026-11-26): complete.** This toolkit is one half of the project's
MATLAB side. The other is *Export MATLAB* in the app (or `python -m
satflight.matlab_export`), which writes a run as a live script that runs it
inside MATLAB on a port of the simulator's engine; see [Using it from MATLAB](../README.md#using-it-from-matlab).

Build Satellite Space Flight scenarios in MATLAB, run them through the
simulator without graphics, and analyse the results as MATLAB tables and
plots. The simulator itself stays in Python: these functions write the same
scenario JSON the app opens, call `python -m satflight.batch`, and read the CSV
it writes back in. No MATLAB toolbox is needed.

```matlab
addpath("path/to/Satellite Space Flight/matlab")

sc = satflight.newScenario("Polar imager", Drag=true, ...
    Epoch=datetime(2026,9,29,12,0,0,TimeZone="UTC"));
sc = satflight.addSatellite(sc, "Imager", satflight.orbitElements(Altitude=550, I="sso"));
sc = satflight.addStation(sc, "Svalbard", 78.23, 15.39, MinEl=5);
path = satflight.saveScenario(sc, fullfile(satflight.repoRoot, "scenarios", "user", "imager.json"));

satflight.checkScenario(path);                       % the simulator's verdict
T = satflight.runScenario(path, Duration="1d", Step=60);
satflight.plotGroundTrack(T, Scenario=sc);
```

Files saved to `scenarios/user/` show up in the app's Open list (Ctrl+O). Two
complete scripts are in `examples/`: `buildScenarioExample.m` (build, check,
run, plot) and `analyzeRunExample.m` (fits J2 nodal regression from a run and
compares it with theory).

## Building scenarios

| function | what it adds |
|---|---|
| `newScenario(name, ...)` | epoch, propagator, force terms (`J2`, `J3`, `J4`, `C22`, `Drag`, `Sun`, `Moon`, `Srp`, `GravityDegree` for the EGM2008 field, `Atmosphere` "table" or "msis" for drag, `CdModel` "fixed" or "dria_sphere" for the physical Cd under "msis", `Tides`, `Relativity` and `Albedo`), integrator settings |
| `addSatellite(sc, name, orbit, ...)` | a satellite, or `Count` copies along one orbit; `Mass`, `Area`, `Cd`, `Cr`, `Color` |
| `addConstellation(sc, name, ...)` | a Walker shell: `Altitude`, `Inclination`, `Total`, `Planes`, `Phasing`, `Pattern` |
| `addStation(sc, name, lat, lon, ...)` | a ground station; `Alt`, `MinEl` |
| `addManeuver(sc, sat, kind, ...)` | a scheduled burn: `Timing`, `T`/`Delay`, `Dv` + `Frame`, `DeltaI`, finite-burn `Thrust`/`Isp`/`Duration` |
| `addLaunch(sc, name, ...)` | a rocket launch: `Vehicle` preset or struct, pad, timing, target orbit, payload (`PayloadMass`, `PayloadArea`, `PayloadCd`, `PayloadCr`) |

Orbits for `addSatellite`:

| function | orbit |
|---|---|
| `orbitElements(...)` | `A` + `E`, or `Altitude`, or `PerigeeAlt` + `ApogeeAlt`; `I` (deg or `"sso"`), `Raan`, `Argp`, `Nu` or `M` |
| `orbitState(r, v)` | ECI position (km) and velocity (km/s) |
| `orbitGeo(lon)` | geostationary slot |
| `orbitSurface(...)` | from a point over the ground: `Lat`, `Lon`, `Alt`, `Speed`, `Azimuth`, `Fpa` |
| `orbitTle(line1, line2)` | a two-line element set |
| `orbitReplay(mission, until)` | a Sentinel-1 unit (`"S1A"`, ...) following ESA's precise orbit files to the end of day `until` (UTC); it is not flown and cannot burn |
| `orbitPrecise(mission)` | its twin: started on the precise orbit at the epoch, then flown |

Every function has `help`, e.g. `help satflight.addManeuver`. Options you
leave out are not written to the file, so the simulator's own default applies.

`loadScenario(path)` reads any scenario (the bundled ones included) into a
struct whose lists are cell arrays, to change and save under a new name.

**Checking.** The simulator is the one judge of what a scenario may contain.
`checkScenario` hands it the file; an unknown option, a value out of range or
an orbit inside the Earth comes back as a MATLAB error (`satflight:python`)
with the simulator's reason. MATLAB itself refuses only what cannot be written
faithfully: a NaN or Inf, an epoch without a time zone, a misspelt option name.

## Running and analysing

| function | |
|---|---|
| `[T, report, E] = runScenario(scenario, ...)` | propagate a struct or file: `Duration` (`"12h"`, `"3d"` or seconds), `Step`, `Out` (keep the CSV), `Events` (keep the event log), `Propagator`; `E` is the event log (`t_s`, `utc`, `kind`, `text`) |
| `T = readRun(csv)` | read a CSV from `runScenario`, `python -m satflight.batch --out`, or the app's Scenarios > Export CSV |
| `plotGroundTrack(T, ...)` | tracks on a coastline map; `Names`, `Scenario` (marks its stations) |
| `plotAltitude(T, ...)` | altitude against time |
| `plotElements(T, ...)` | a, e, i, RAAN, argument of perigee (unwrapped) and altitude |
| `plotOrbit3D(T, ...)` | trajectories in ECI around a to-scale Earth |

`T` has one row per satellite per sample: `t_s`, `utc` (datetime, UTC),
`name`, `status`, ECI `x_km`..`vz_kms`, `alt_km`, `lat_deg`, `lon_deg`, and the
osculating `a_km`, `e`, `i_deg`, `raan_deg`, `argp_deg`, `nu_deg`. Select a
satellite with `T(T.name == "ISS", :)`.

## The Sentinel-1 year study

| function | |
|---|---|
| `S = readStudy(folder)` | the study's CSVs (`docs/analysis/sentinel1` by default) as five tables |
| `plotStudy(S, ...)` | the report's figures: `Figures` any of `"elements"`, `"track"`, `"accuracy"` |

`S.daily` has one row per satellite per day (revolution-mean `a_km`, `e`,
`argp_deg`, `i_deg`, `ltan_h`, and the ground track's `track_rms_m` and
`track_max_m`); `S.phasing` how far 1C runs behind 1A each day; `S.burns` every
manoeuvre window (`kind` `"burn"`) and every control window between them
(`"placebo"`), sized from the jump in the mean elements; `S.arcs` one row per
weekly accuracy arc, with the fitted drag and the R/S/W prediction error for
three days, `S.arcs_msis` the same for the arcs fitted again with NRLMSIS
drag, and `S.arcs_msis_dria` with NRLMSIS and the physical drag coefficient.
Dates are UTC datetimes, a blank number is NaN, and `note` and `error` say why a window or arc has none. The tables come from
`tools/sentinel1_study.py`; `save("study.mat", "-struct", "S")` keeps them as a
MAT file.

```matlab
S = satflight.readStudy();
a = S.arcs(S.arcs.error == "" & S.arcs.mission == "S1A", :);
median(a.day3_s_m)            % along-track error after three days, m
satflight.plotStudy(S, Figures="accuracy");
```

## Exporting a running simulation

The app's Scenarios dialog (Ctrl+O) has an **Export MATLAB** button. It writes
a live script to `scenarios/user/exports/` that runs the simulation again in
MATLAB on its own, starting at the current moment or at the scenario's start
(your choice), either **with a cross-check** against the simulator (the
default) or **MATLAB only** (`--no-compare` from the command line): no
cross-check section, no `crossCheck` setting and none of the comparison code,
so it needs nothing but MATLAB. Open it in the Live Editor and press Run. Its
sections:

1. **Settings**: `duration`, `step`, `crossCheck` (with a cross-check), with launches
   `planLaunches` (false: fly the simulator's plan; true: find the launch
   window and search the pitch kick here, as the simulator does when a
   scenario loads, e.g. after editing a launch), `animate`, `animationFile` and
   `animation3DFile` (see Animation), `figureFolder` and `resultsFile` (see Save).
2. **Scenario**: epoch, force model, propagator, each satellite's exact ECI
   state (with a comment saying what orbit it is: perigee x apogee altitude
   and inclination, sub-orbital or escaping), drag properties and sunlight
   reflectivity, the
   scheduled burns, ground stations.
3. **Launches**: per launch the vehicle's stages, the site, the target orbit
   and timing, the simulator's plan and, for a vehicle exported in powered
   flight, its flight state.
4. **Run**: `[T, events, launches, burns, objects] = satflightRun(...)`. `T` is the same table
   as `readRun` above, a payload from its pad and each spent stage from its
   separation; `events` the event log, line for line as the simulator writes
   it; `launches` per launch the outcome, insertion orbit, delta-v budget and
   losses, max Q, and the ascent profile (`profile`, `marks`, and the plan's);
   `burns` each burn in the order it fired, with its delta-v in total and along
   the velocity, orbit normal and binormal (VNB) at ignition, its mass before and
   after, and the exact state just before and just after it (where `T` has the
   run only at its samples); `objects` each object's family, drag area and
   coefficient, final and dry mass, and reflectivity (Cr). Shown: `keyEvents` (launches, burns, alerts), `atEnd` (where each object is
   at the end of the run) and `launchTable`.
5. **Constellation phasing** (with two to 24 objects, as every one is compared with every other at each node; right after the run,
   the project's centre): `nodes` has every ascending equator crossing (time,
   longitude, the RAAN there), `phasing` how each satellite's companions on its
   orbit sit at each crossing (how far ahead, the plane offset, the track offset
   on its repeat cycle), read as the simulator's Telemetry PHASING rows read
   them, and `phasingSummary` one row per pair: how far the companion trails,
   the plane and track offsets, the repeat cycle and how many days after the
   reference it flies each track (Sentinel-1C: 176.3 deg behind 1A, its plane
   0.25 deg west, on 1A's 175 tracks 6 days after it). Five figures: the phase
   angle over the run, the plane and track offsets, where the satellites sit on
   their orbit (a polar diagram with the angle between them), every equator
   crossing, and the repeat cycle's tracks by day (`duration` of 12 days shows
   Sentinel-1's whole cycle). In a run with Sentinel-1, `measured` carries what
   ESA's precise orbits show over the study, and the figures draw it beside the
   simulation. With ground-track keeping (`sim.trackKeeping`; the default pair
   keeps within 50 m), the engine flies the simulator's keepers (a burn half an
   orbit after the node where the fitted drift would leave the band), `keeping`
   has each kept crossing's offset from its reference track and `keepingSummary`
   per satellite the offsets, its burns and their cost a day; two more figures
   show the offsets with the burns marked and the delta-v adding up against ESA's
   measured rate (about 1 mm/s a day each).
6. **Plots**: ground track (with the night side and the point where the Sun
   is overhead at the end of the run), altitude, elements (only while an
   object is in an orbit that clears the Earth, so an ascent leaves a gap; the
   node only out of the equator, the perigee only for e of 0.01 or more), 3-D
   orbits (around
   the Earth with its coastlines, turned as it is at the end of the run), and
   each ascent (`satflightPlotAscent`), of the objects in `shown`: all of them
   up to 12, past that those still in orbit first. Set `shown` to the names
   you want.
7. **Passes and eclipses**, from the event log: `passes` (with ground
   stations) has each station pass in the order they happen, its AOS and LOS,
   minutes in view and the highest elevation at the samples in between, and
   `coverage` each station's passes, objects seen, minutes with at least one
   in view (and their share of the run) and the longest wait with none;
   `eclipses` each object's number of eclipses, minutes in shadow, longest,
   and share of its time in the run; a timeline draws both for the objects in
   `shown`, and a sky plot (`satflightPlotSky`) each station's sky with their
   passes across it, azimuth from north and elevation from the rim to
   overhead. `betaAngles` has each object's beta angle (the Sun's angle to its
   orbit's plane) at its samples in orbit, with the limit beyond which a
   near-circular orbit never enters the shadow, and a plot draws them. A pass or
   eclipse under way when the run (or the object) ends has LOS or stop `NaT`.
   The simulator logs these only while a run has at most 40 objects; past
   that the section says so.
8. **Maneuvers and close approaches** (each part only where it can have
   rows: maneuvers with scheduled burns or launches, which schedule their
   circularization; approaches with two objects or more), from the event log:
   `maneuvers` has each burn carried out, when, its label and delta-v, and
   `deltaV` each object's total; `approaches` each pair that came within
   10 km, the time of closest approach and the distance then, closest first.
9. **Orbit transfers** (with burns): `transfers` has each burn and what it did
   to the orbit: delta-v in total and by direction, perigee, apogee,
   inclination and period just before and just after (from the exact states),
   and the propellant used. Per object that burns, `satflightPlotTransfer`
   draws the transfer in 3-D (the orbit before dashed, the path between the
   burns, the orbit after, each burn numbered by its row of `transfers`, with
   its delta-v and an arrow along it) and edge-on, looking along the line where
   the first and last planes cross, so a plane change shows as their angle.
   `satflightPlotDeltaV` is the delta-v budget (each burn by direction, added up
   over time, and the mass the rocket equation leaves); `satflightPlotBurnWindow`
   the perigee, apogee, inclination and period over the part of the run that
   holds the burns, each impulse a clean step.
10. **Orbit evolution**: `drift` has, per object, how its orbit changes after
   its last burn, fitted with a straight line over its samples in orbit (two
   orbits at least, or it is left out, saying so): the period and mean perigee
   and apogee, the change of the mean semi-major axis per day (drag lowers it;
   J2's short-period swing taken out), and the drift of the node and of the
   perigee per day beside what J2 theory gives for that orbit.
11. **Physics diagnostics**: `diagnostics` has, per object and sample in orbit,
   specific energy (two-body and with the potential of the gravity terms the
   run applies), angular momentum and its z part, speed, radius, period, the
   Jacobi constant, and the acceleration from each force applied (central
   gravity, J2, J3, J4, C22, drag, the Sun, the Moon, sunlight, the EGM2008
   field). `conservation`
   checks the integrator: per
   coast between burns, how far the quantity physics keeps there drifted
   (energy, or the Jacobi constant with C22 or the EGM2008 field, which turn
   with the Earth),
   relative to its size, and whether drag makes it fall (with the Sun, the Moon
   or sunlight pressure on, nothing is kept and it says so). A figure plots them,
   the forces on a log scale, and the energy drift since each coast began.
12. **Animation** (`animate = false` to skip it): plays the run back, the
   ground track, with the night side shaded, beside the orbits around the
   turning Earth, each object over its last orbit and marked where it is
   (o in orbit, x come down or gone), with the latest lines of the event log.
   In the Live Editor every frame is drawn and the output is an animation with
   playback controls; in a figure window it plays in 20 s, or as fast as its
   frames draw if that is slower; a `matlab -batch` run draws only the last
   frame. `animationFile = "run.gif"` (or `"run.mp4"`) also writes every frame
   to an animated GIF (or an MPEG-4 video) that plays in the same time; drawing
   and writing each frame takes a while. Then the 3-D animation
   (`satflightAnimate3D`): the orbits about the turning Earth, larger, with
   trails that fade with age, each object's current orbit dotted, a flash and
   an arrow where a burn fires, and the camera turning; its frames bunch up
   about burns and launches and spread out over the coasts, so a transfer does
   not flash past (the title gives the speed). `animation3DFile` saves it.
13. **Save**: with `figureFolder = "figures"`, saves every figure there as a
   PNG at 300 dpi and a PDF (vector graphics; a figure with the 3-D Earth as an
   image at 300 dpi) named after the figure, and both animations as MP4
   (`savedFiles` lists the figures). With `resultsFile = "run.mat"`, saves
   `sim`, `T`, `events` and every table the sections before made to that
   MAT-file (`load("run.mat")` brings them back).
14. **Gap to the precise orbit** (with a Sentinel-1 twin and the replay of its
   unit): `truthGap` has the twin's radial, along-track and cross-track offset
   from the replay at every sample while both fly, and a figure plots them.
15. **Cross-check** (not in a MATLAB-only script): runs the Python simulator on the same scenario through
   this toolkit, tabulates and plots the position difference
   (`satflightCompare`) and pairs up the two event logs (`satflightCompareEvents`).
   It needs this folder and Python; set `crossCheck = false` to skip it elsewhere.

Every figure follows MATLAB's light or dark theme, and changes with it: the
colours the theme does not set itself (the map's day and night sides, the
coastlines, the Earth, stations, burn marks, labels) come from one palette per
theme (`satflightPalette`), applied again whenever a figure's theme changes.

The code after the sections is a port of the simulator's own: forces J2-J4,
C22, the EGM2008 field to degree 70 (Cunningham's recursion; its
coefficients in the script, the same doubles the simulator uses), drag, the Sun's and Moon's gravity (the almanac positions) and sunlight
pressure through the Earth's penumbra; every burn kind and timing; finite burns; the Kepler and J2-mean
propagators; the rocket ascent step for step (fixed 1 s RK4, thrust varying
with altitude, drag, throttling, vertical rise, pitch kick, gravity turn,
closed-loop guidance, staging, fairing jettison, cutoff on the target energy,
spent stages, circularization at apogee); the launch planner (launch windows
into a RAAN or another satellite's plane, the pitch-kick search); the
simulator's step boundaries (liftoffs, ascent syncs every second, burns); and
its events (eclipses with the conical shadow, station AOS/LOS, close
approaches, re-entry at 80 km, impact, escape); and the replay of Sentinel-1's
precise orbits, read from ESA's POEORB files when the script runs (`dataFolder`
in Settings: blank for `$SATFLIGHT_DATA`, else `~/satflight-data`, where
`tools/fetch_poeorb.py` and `tools/fetch_eop.py` put them) with the reader's
checks, polar motion taken out with the IERS table, and the same interpolation
between the 10 s samples; a day missing from the folder stops the run, naming
it. Drag through NRLMSIS 2.1 (`Atmosphere="msis"`) is the one part not ported:
the script calls pymsis, the model the simulator uses, in MATLAB's own Python
(see below), with the measured space weather it reads itself from
`dataFolder` (CelesTrak's `SW-All.csv`, `tools/fetch_space_weather.py`) by the
simulator's rules, refusing a time whose inputs reach a prediction. (A MATLAB
translation of NRLMSIS would fall under NRL's research licence, so it is
called rather than copied.) Numerical runs use the
simulator's own integrators, ported step for step: its adaptive Dormand-Prince
5(4) `dopri5` (the same error norm and step control, a 10 s first step, the step
size carried from one stretch of the run to the next) or the fixed-step `rk4`,
`wh` (Wisdom-Holman) and `leapfrog` at the scenario's `h_fixed`, truncation
error and all. The run is advanced and sampled as the simulator's batch runner
does it: the physics keeps its own steps, never shortened for a sample, and a
sample between two step ends is integrated on the side from the last one. At
the end of every step it looks, as the simulator does, for objects that have
left (below 80 km and descending, a dip below 80 km and back up within the
step, beyond the sphere of influence) and for events, and logs each at the
moment it happened within the step, found on the step's Hermite curve.

`tests/ExportTest.m` exports several scenarios that between them use every
feature (`launch_day.json` from the start and mid-ascent among them), and
`tests/BundledExportTest.m` every scenario in `scenarios/`, from its start and
an hour in. Every script they export must pass MATLAB's Code Analyzer with
nothing to mark (`codeIssues`), and its passes, eclipses, maneuvers and close
approaches must match its event log line for line, its `burns` the logged
delta-v (and, for every kind of burn, the simulator's own state just before and
after it, from `tests/burn_states.py`), with what physics conserves over each coast
held to 1e-6, and every text in every figure readable (4.5:1 contrast) in the
light and the dark theme, with the highest elevation
of every pass of 10 minutes or more above the station's mask (the elevation
the simulator measures); its node and perigee drifts must be within 10% (or
0.05 deg/day) of J2 theory, the sky plot drawn exactly when a plotted pass
has a sample, each station's coverage agree with its passes, and every eclipse
begin where the object's beta angle is within its limit (one beyond it all the
run has none). Both require the same objects at the same samples, the same
statuses, positions within 10 m while in orbit, launch and maneuver events
identical to the millisecond, every other event within 0.1 s and with the same
text (a re-entry's speed included). `ExportTest/everyIntegrator` runs each
fixed-step integrator through the same checks; there, as with the Kepler and
J2-mean propagators, the runs agree to well under a millimetre.

One difference remains possible, and only with `dopri5`. The two programs do the
same arithmetic in a different order (numpy and MATLAB round the last bit of a
sum differently), and while an object falls through the dense air the step-size
control amplifies that roughly tenfold per step, so after such a fall the two
runs' steps can drift out of phase. Positions and event times are untouched by
that (each is accurate to the integrator's tolerance on any grid), but what
happens at a step's end can differ: an object that re-enters is frozen at the
end of its step, so its final position can differ by one step's travel, and a
pass shorter than a step (a satellite grazing a station's elevation mask for
under a minute, a brief shadow) can be seen by one program only; the two lines
of such a pass are allowed to be missing from the other log together. An object
coming down through the dense air (a sounding rocket's payload, a spent stage)
is held to 50 m rather than 10.

## Which Python

The functions run `python` from the PATH with this checkout first on
`PYTHONPATH`. If that is not the Python with numpy installed, point at the
right one before calling them:

```matlab
setenv("SATFLIGHT_PYTHON", "C:\path\to\python.exe")
```

A script whose drag uses NRLMSIS runs pymsis inside MATLAB (`py.` calls), so
that Python must be one MATLAB supports (R2026a: not 3.14) and have pymsis:

```matlab
pyenv(Version="C:\path\to\python.exe")   % once; MATLAB remembers it
% or, for one session, before any Python loads:
setenv("SATFLIGHT_MSIS_PYTHON", "C:\path\to\python.exe")
```

and in that Python, `python -m pip install pymsis`. Without it the script
stops with `satflight:pymsis`, saying which Python it tried.

## Tests

```bash
matlab -batch "addpath('matlab'); assertSuccess(runtests('matlab/tests'))"
```

`tests/test_matlab.py` runs the same suite under pytest when MATLAB is on the
PATH (and is skipped, saying so, when it is not). It reads every bundled
scenario through MATLAB and back and has the simulator confirm nothing changed,
builds a scenario with every kind of entry and runs it, and checks that the
simulator's refusals reach MATLAB as errors.
