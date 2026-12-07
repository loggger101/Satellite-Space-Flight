# Satellite Space Flight

An Earth-centered, fully 3-D satellite orbit simulator written entirely in
Python: a numpy physics engine plus an interactive **pygame** front end.
Build scenarios with any number of satellites in any orbits, or launch them
on multi-stage rockets from anywhere on Earth, then calculate and watch them
evolve under real perturbing forces.

**Status (2026-11-26): complete. No further work is planned.**
The project set out to map Sentinel-1A and
1C and their constellation phasing against ESA's precise orbits, and it does.
The finished project has three parts:

1. **The simulator:** the numpy physics engine and pygame front end described
   below, with rocket launches from any pad on Earth.
2. **Sentinel-1A and 1C, validated against real data.** The ground truth is
   ESA's precise orbit files (POEORB, a few cm accurate, one per satellite per
   day). Eleven months of them (July 2025 to May 2026) are studied, together
   with IERS polar motion and UT1, CelesTrak and NOAA space weather for
   NRLMSIS, and the EGM2008 gravity field from ICGEM. Fitted to one day and
   flown on, the simulator keeps Sentinel-1 within about 9-10 m along-track
   after a day (median over 96 weekly arcs). From the study come:
   - the pair's measured phasing as the opening scenario (1C 176.3 deg behind
     1A), each satellite held on its ground tracks;
   - a launch from Vandenberg into those slots;
   - a live phasing view in Telemetry.

   The data stay outside the repository (about 0.5 GB). The `tools/fetch_*.py`
   scripts download them again; see
   [Sentinel-1 precise orbits](#sentinel-1-precise-orbits).
3. **The MATLAB converter.** *Export MATLAB* (or `python -m
   satflight.matlab_export`) turns any simulation into a MATLAB live script
   that runs it again inside MATLAB (Python is needed only for NRLMSIS drag
   and the optional cross-check). It carries a MATLAB port of the whole
   engine ([`satflight/matlab_runtime.m`](satflight/matlab_runtime.m), about
   7,400 lines): the propagators and every force, rocket ascents, the launch
   planner, the event log, and the phasing with ESA's measured values beside
   it. By default it also cross-checks itself against the Python run. The
   [`matlab/`](matlab/README.md) toolkit builds scenarios and reads results
   from MATLAB. See [Using it from MATLAB](#using-it-from-matlab).

See [docs/analysis/sentinel1/report.md](docs/analysis/sentinel1/report.md) for
the full study and [docs/SCOPE.md](docs/SCOPE.md) for what is modelled and
what was left out.

## Start it

- **Windows:** double-click **`Start Satellite Space Flight.bat`** in this folder.
- **macOS:** double-click **`Start Satellite Space Flight.command`** (the first
  time, right-click it and choose *Open*).
- **Linux, or any terminal:** `python3 start.py`

All you need is [Python 3.10 or newer](https://www.python.org/downloads/). On
Windows, tick *Add python.exe to PATH* on the installer's first screen. The
first start installs numpy and pygame-ce by itself, which needs an internet
connection and takes about a minute. After that, it starts in a couple of
seconds.

The simulator opens on a start menu that fills the window. Nothing is loaded or
running until you choose. At the top, **Sentinel-1 mission** opens the
project's own scenario: Sentinel-1A and 1C on their reference orbit. Under it,
the menu sets up a new simulation of your own: its name,
start date and time (UTC, or **Now**), what it begins with (one satellite, a
constellation, a rocket launch or an empty Earth, and the matching form opens
next; a line under the form says which), time speed, ground stations, and the
physics (propagator, integrator, J2/J3/J4, C22, air drag and solar activity).
Beside it, **Open a file** takes a scenario
(`.json`) or TLE file: type its path, **Browse...** (`Ctrl+O`) for it, or click
one you saved. The other bundled scenarios, proofs of concept that each show
one idea, wait behind **Demos** (`D`), which shows them in place of the form;
`Esc` or **Back to setup** returns. `Ctrl+N` (or
**Start menu** in the left panel) brings the menu back and holds the simulation
still; `Esc` or **Resume** returns to it where it stopped. `H` lists every key.
To open a scenario file directly, drop it onto the Windows launcher.

<img src="docs/images/start_screen.png" alt="Start screen" width="640">

<details>
<summary><b>If it does not start</b></summary>

- **"needs Python 3.10 or newer, and none was found"**: install Python from
  [python.org](https://www.python.org/downloads/) (Windows: tick *Add
  python.exe to PATH*), then double-click the launcher again.
- **Setup failed**: check the internet connection and start again. To rebuild
  from scratch, run `python start.py --reinstall`.
- **macOS says the file cannot be opened**: right-click it, choose *Open*, and
  confirm. If Terminal says *permission denied*, run
  `chmod +x "Start Satellite Space Flight.command"` once.
- **Where the setup goes**: if your Python already has numpy and pygame-ce,
  the launcher uses it and installs nothing. Otherwise it creates a private
  environment for this computer (Windows: `%LOCALAPPDATA%\SatelliteSpaceFlight`,
  macOS: `~/Library/Application Support/SatelliteSpaceFlight`, Linux:
  `~/.local/share/satellite-space-flight`). It stays outside the project
  folder, so a synced folder never carries it between machines. Delete that
  folder to remove it.

</details>

### From a terminal

```bash
pip install -r requirements.txt
python -m satflight                                   # start menu
python -m satflight scenarios/hohmann_to_geo.json     # straight into a scenario
```

The front end uses [pygame-ce](https://pyga.me), the maintained community
edition of pygame (same `import pygame` API; it also ships wheels for Python
3.13/3.14, which classic pygame does not yet). The optional
`pip install sgp4` gives proper SGP4 initialization of TLEs; matplotlib (in
`requirements.txt`, or `pip install .[study]`) draws the Sentinel-1 study's
figures. The Earth texture
(NASA Blue Marble) and coastlines (Natural Earth) are bundled in `assets/`;
`python tools/fetch_assets.py` re-downloads them.

## Gallery

![Overview](docs/images/overview.png)

| Changing an orbit: parking orbit to GEO, previewed and explained | Hohmann transfer to GEO |
|---|---|
| ![Orbit change](docs/images/orbit_change.png) | ![Hohmann](docs/images/hohmann.png) |
| **1,584-satellite Walker shell** | **Molniya / Tundra in the Earth-fixed frame** |
| ![Starlink-like shell](docs/images/starlink.png) | ![Molniya](docs/images/molniya_ecef_map.png) |
| **J2 precession study with telemetry plot** | **Following the ISS over Canada** |
| ![J2](docs/images/j2_plot.png) | ![Follow camera](docs/images/follow_iss.png) |
| **Orbit inspector: a Molniya satellite near apogee** | |
| ![Orbit inspector](docs/images/orbit_inspector.png) | |

## Launching from anywhere on Earth

Press `U` (or **Launch**) and fly a rocket from any point on the planet: pick
one of fifteen real launch complexes, type a latitude and longitude, or just
click the map. Choose a vehicle (Falcon 9, Electron, Saturn V, a sounding
rocket, or your own stages), the payload, and the orbit you want (perigee,
apogee, inclination, north- or southbound), then when to go: now, after a
delay, or at the next **launch window** into a plane of given RAAN or into
another satellite's plane.

The dialog flies the whole ascent on paper while you type and shows the
ground track, the altitude profile with its staging events, the orbit
reached, the propellant to spare and the delta-v budget (gravity, drag and
steering losses). If the rocket cannot make it, it says why.

Then the simulation flies it: the vehicle waits on its pad turning with the
Earth, lifts off, rises vertically, pitches over, flies a gravity turn
through the atmosphere, drops its first stage and fairing, and steers its
upper stage with closed-loop guidance to the requested orbit. At cutoff the
payload separates and orbits like any other satellite; the spent stages
become objects too, so the first stage falls back and re-enters while the
upper stage stays in orbit next to its payload. While it climbs, the right
panel shows the ascent: mission clock, stage propellant, altitude against
downrange (planned and flown), dynamic pressure, g-load, pitch, the orbit
taking shape and the time to cutoff.

| Launch dialog: a Falcon 9 from a clicked site in central Australia | Launch day: a Falcon 9 in its second-stage burn over Florida |
|---|---|
| ![Launch dialog](docs/images/launch_dialog.png) | ![Ascent](docs/images/launch_ascent.png) |

## What it simulates

**Dynamics** (all vectorized over the whole satellite ensemble)

- Two-body gravity plus zonal harmonics **J2, J3, J4** and the tesseral **C22/S22** term
  (the Earth's equatorial ellipticity, which makes geostationary satellites drift), or
  the full **EGM2008** field to degree and order 70 in their place
- **Sun and Moon gravity** and **sunlight pressure** (cannonball `Cr`, off in the
  Earth's shadow)
- **Solid-Earth tides** of the Sun and Moon and the **relativity** (Schwarzschild)
  term, as IERS 2010 gives them, and the **Earth's albedo and infrared** pushing on the
  satellite (Knocke's model) (switches)
- **Atmospheric drag** (piecewise-exponential atmosphere, or **NRLMSIS 2.1** driven by
  measured space weather; co-rotating with the Earth,
  solar-activity scale factor)
- Impulsive burns and **finite-thrust burns** with propellant use (Tsiolkovsky), and an
  optional dry mass at which the propellant runs out
- **Rocket launches**: multi-stage ascent with thrust and Isp following the US Standard
  Atmosphere's pressure, drag, staging, fairing jettison, an optional g-limit, a gravity
  turn and closed-loop guidance

Every term is a switch in the scenario and in Physics (`P`). The demos fly the
Earth's J2-J4. The Sentinel-1 work flies the full set: started from one of ESA's
precise states, Sentinel-1A stays within 49 m of its real track after 6 h,
against 938 m with J2-J4 alone, before any fitting.
[docs/SCOPE.md](docs/SCOPE.md) has what is in and out.

**Propagators**

| name | method | use |
|---|---|---|
| `cowell` | numerical integration of every enabled force: Dormand-Prince 5(4) adaptive (default), RK4, Wisdom-Holman (Kepler drift + perturbation kicks), or leapfrog | accuracy, perturbation studies |
| `kepler` | exact analytic two-body motion (universal variables) | reference, very long runs |
| `j2mean` | analytic two-body + J2 secular drift of RAAN, perigee, mean anomaly, timed by the mean semi-major axis | thousands of satellites |

**Initial conditions** - classical elements (a/e, perigee/apogee, or circular
altitude, all mean values when J2 acts; `"i": "sso"` gives the sun-synchronous
inclination, tuned to the run's zonal field), ECI state
vectors, **launch from the surface** (lat/lon/alt, ground speed, azimuth,
flight-path angle, including Earth-rotation velocity), geostationary slots,
TLEs, copies spread along an orbit, and **Walker delta/star constellations**.

**Changing an orbit** - "Change orbit to..." takes the orbit you want
(perigee, apogee, inclination) and plans the two burns that reach it, splitting
the plane change between them the cheapest way: from a 185 km, 28.5 deg parking
orbit to GEO it puts 2.2 deg on the transfer-injection burn and the rest at
apogee, 4.27 km/s against 4.30 with the whole turn at apogee. While you plan,
the 3-D view draws the transfer arc, each burn and the orbit it ends in, and a
card beside it explains every burn (when, where, delta-v split into speed and
turn), the propellant, and the orbit before and after. A **burn node**
(`Shift+B`) shapes a burn by hand: drag its prograde, normal and radial handles
on the orbit and watch the new orbit follow.

**Mission planning** - Hohmann and bi-elliptic transfers, circularization,
plane changes at the nodes, **Lambert rendezvous** (with an automatic search
for the cheapest time of flight whose arc stays above the atmosphere), and
arbitrary V/N/B or RSW or ECI impulses, each schedulable now, after a delay, or
at the next periapsis / apoapsis / ascending / descending node. Planners aim
with the run's own forces: a rendezvous planned with J2 and drag on arrives
within metres, a transfer's far apsis lands on the target radius, and
"circularize" leaves no free eccentricity under J2.

**Events** - maneuver execution, eclipse entry/exit, ground-station AOS/LOS,
close approaches between satellites, re-entry, surface impact and escape from
Earth's sphere of influence, each stamped at the moment it happens (found
between integration steps, not at their ends).

**Displays**

- 3-D view with a ray-traced, textured Earth lit by the true Sun: soft terminator with
  twilight band, sun glint on the oceans, atmospheric limb and halo that redden at sunset,
  exact Earth occlusion of orbits
- Star field with stellar colors and the Milky Way along the true galactic plane; the Sun
- Satellites glow in sunlight and dim when they pass into Earth's shadow
- Inertial (ECI) or Earth-fixed (ECEF) frame; follow-camera on any satellite
- Osculating orbits, perturbed trails, velocity vectors, apsides and node markers, coverage
  footprint, ground-station links
- 2-D ground-track map with day/night shading and the sub-solar point
- **Orbit inspector** for the clicked satellite:
  - *in 3-D*: its translucent orbital plane slicing the globe, the equatorial plane, the
    lines of nodes (AN/DN) and apsides (with perigee and apogee altitudes), every angle
    (inclination, RAAN from the vernal equinox, argument of perigee, true anomaly, or
    argument of latitude for near-circular orbits) as a shaded wedge with an arrow showing
    which way it is measured, the angular-momentum and velocity vectors, and a callout
    card beside the satellite. Every element is labeled and joined to what it marks; a key
    in the corner says what each one spans (click it to fold it away).
  - *in the Orbit tab*: the orbital plane face-on to scale with the Earth's shadow cut
    through it, an edge-on inclination view, a view from the north pole with RAAN, the Sun
    and the local time of the ascending node, a timeline of the next revolution (sunlight,
    eclipse, apsis and node passes), altitude and speed gauges, and a property sheet of
    shape, orientation, timing, speeds, J2 drift, sun-synchronous inclination, beta angle,
    shadow fraction, the spacecraft's mass and drag figures, and its estimated
    orbital lifetime (with solar maximum and minimum, and the 5- and 25-year
    deorbit rules; under NRLMSIS from the run's date through NOAA's solar-cycle
    forecast, with its busy and quiet bands)
- Telemetry tab: geodetic position, osculating elements, J2 drift rates, beta angle,
  illumination, **acceleration budget per force**, energy conservation check, propellant
  and delta-v, station look angles, and the **phasing** of satellites sharing an orbit
  (how far ahead or behind, the plane offset, and how far off each other's repeat
  tracks they cross the equator)
- **Ground-track keeping** (a scenario's `track_keeping`): at each ascending node a
  satellite's crossing is measured against its repeat cycle's reference tracks, and
  before drag walks it out of its band an along-track burn turns the drift around,
  as ESA keeps Sentinel-1 (the burns go through the event log and the propellant
  budget like any other)
- Time-history plots (altitude, speed, a, e, i, RAAN, argument of perigee, perigee height,
  energy drift)

## Controls

Rest the mouse on any part of the window (a button, a readout in the top bar,
a row of the right panel, a diagram, a dot on the map, a satellite or the
Earth in the 3-D view, a field in a dialog) and a tip explains what it is and
what it does, with its keyboard shortcut.

| input | action |
|---|---|
| left-drag / wheel | orbit / zoom camera (the wheel scrolls the panel or event log under the mouse); click a satellite to select and inspect it, double-click to follow it |
| right-click a satellite | its menu: follow, edit, maneuver, burn node, plot, delete (in the list or the 3-D view) |
| click an event in the log | select the satellite it names (twice: follow it) |
| `Ctrl+F` | find a satellite: the list shows only names containing what you type; `Up` / `Down` step through them, `Esc` clears |
| arrow keys, `+` `-` | rotate / zoom camera |
| `Space`, `,` `.`, `1` | pause, slower/faster time warp, real time |
| `Tab` / `Shift+Tab`, `F` | next / previous satellite (of those listed), follow it |
| `E` | ECI / ECEF frame |
| `O` `T` `L` `V` `X` `C` `R` `K` | orbits mode, trails, labels, vectors, axes, footprint, GEO ring, coastlines |
| `D`, `Q` | selected orbit's geometry (full / basic / off), right panel tab (orbit / telemetry) |
| `PgUp` `PgDn` `Home` `End` | scroll the right panel (or drag its scrollbar) |
| `M` `G` `I` | ground-track map, plot, hide panels |
| `A` `W` `B` `N` `P` | add satellite, Walker constellation, maneuver, ground station, physics |
| `Shift+B` | burn node on the selected satellite: drag its handles in the view, `Enter` schedules it |
| `U` | launch a rocket from anywhere on Earth |
| `Ctrl+N`, `Ctrl+O`, `Ctrl+S`, `Ctrl+R`, `Ctrl+Q` | start menu, scenarios, save snapshot, reset, quit |
| `Ctrl+E`, `Del`, `F12`, `H` / `F1` | edit / delete satellite, screenshot, help (`Esc` closes it) |
| `F11` or `Alt+Enter` | fullscreen on / off (`Esc` also leaves it; `--fullscreen` starts in it) |
| drop a file on the window | a scenario `.json` opens; a TLE file (2- or 3-line, e.g. from Celestrak) adds its satellites |

The window and fullscreen use the screen's native resolution. On Windows with
display scaling (125 %, 150 %, ...) the panels and text are drawn that much
larger, so they keep the size you chose but stay sharp instead of being
stretched by Windows. `--ui-scale 1.5` picks another size.

Every dialog shows a live preview (resulting orbit, transfer delta-v, burn
duration) before you commit. Plan maneuver and the burn node sit at the right
edge instead of over the view: the planned path is drawn in 3-D (the two-body
estimate at once, then the plan aimed with the run's forces), and dragging or
scrolling beside them still turns and zooms the view. A click on a choice opens its list of options
(arrow keys and `Enter` pick from it too; the wheel steps through them without
opening it). Text fields edit where the caret is: click to place it, `Home` /
`End` and the arrows move it; tabbing into a field or `Ctrl+A` selects its
text so typing replaces it, and `Ctrl+C` / `Ctrl+V` copy and paste.

## Scenarios

Scenarios are JSON files (see [`satflight/scenario.py`](satflight/scenario.py)
for the format). They are read strictly: a misspelt or unknown key, a value
out of range (an orbit inside the Earth, a negative mass) or an unknown option
(propagator, frame, pattern) stops the load with a message naming the place,
never a quiet default. Forces outside the Earth-only scope (Sun, Moon, solar
radiation pressure, the old `cr`) are the one exception: they are listed in
the event log as ignored. Bundled examples, regenerated by
`python tools/make_scenarios.py`:

| file | shows |
|---|---|
| `default.json` | Sentinel-1A and 1C on ESA's reference orbit: 693 km dawn-dusk sun-synchronous, frozen (e and spacing as the precise orbits show), 175 orbits in a 12-day repeat, 1C 176 deg behind 1A with its plane 0.25 deg west, so it flies 1A's ground tracks, each kept within 50 m of them by along-track burns about a week apart (the scenario that opens with no file given) |
| `orbit_tour.json` | LEO, SSO, MEO, GEO, Molniya and GTO together |
| `hohmann_to_geo.json` | two-burn LEO to GEO transfer |
| `gto_to_geo.json` | Cape Canaveral to GEO two ways: one apogee burn from GTO, or two burns from a parking orbit with the plane change split |
| `rendezvous.json` | Lambert intercept and velocity match |
| `starlink_shell.json` | 1584/72/17 Walker delta shell |
| `gps_constellation.json` | 24/6/1 MEO constellation |
| `polar_star.json` | Iridium-like Walker star with its seam |
| `drag_decay.json` | three ballistic coefficients at 300 km |
| `j2_precession.json` | nodal regression vs inclination, frozen perigee at 63.4 deg |
| `geo_drift.json` | GEO satellites drifting toward 75 E / 105 W under the C22/S22 term |
| `molniya_tundra.json` | HEO ground tracks and high-latitude coverage |
| `launches_and_arcs.json` | sub-orbital hops, orbit insertion, escape (burnout states) |
| `sentinel1_launch.json` | Sentinel-1A and 1C lifted from Vandenberg on Falcon 9 a few days before the study (not the real dates) and flown, with a phasing burn, an aimed transfer and an arrival burn each, onto the states ESA's precise orbits give them at 2025-07-01 00:00:02 UTC (arriving within a metre), then kept on their tracks |
| `launch_day.json` | six rocket launches from four continents, one into the ISS plane |

"Save snapshot" writes the current state as a new scenario whose epoch is
the current simulation time (into `scenarios/user/`). A finite burn under way
carries on in the snapshot, and so does a launch: a vehicle on its pad keeps its
plan (liftoff time, plane, pitch kick), and one in powered flight keeps its
whole flight state (stage, propellant, steering) and goes on flying. "Export MATLAB" writes the simulation as a MATLAB
live script (see [Using it from MATLAB](#using-it-from-matlab)).

The start menu shows every bundled scenario, with a short label and a
plain-language line from [`satflight/ui/welcome.py`](satflight/ui/welcome.py):
`MISSION` (the Sentinel-1 box at the top; more Sentinel-1 scenarios go there)
or `DEMOS` (behind the Demos button). A new bundled scenario needs an entry in
one of them (a test checks).

## Calculating without graphics

```bash
python -m satflight.batch scenarios/hohmann_to_geo.json --duration 8h --step 60 --out run.csv
```

(add `--events events.csv` for every line of the event log) prints a summary
(final elements, delta-v, events) and writes position,
velocity (in the simulator's ECI frame, which is of date, not J2000), geodetic
coordinates and osculating elements for every satellite at every step. The engine is an ordinary library too:

```python
from satflight.scenario import Scenario
from satflight.simulation import Simulation
from satflight.maneuvers import Maneuver

sim = Simulation(Scenario.load("scenarios/orbit_tour.json"))
sim.schedule(Maneuver("ISS", "impulse", dv=(0.010, 0, 0)))   # +10 m/s prograde
sim.advance(86400)
```

## Using it from MATLAB

The `matlab/` folder is a MATLAB toolkit (no toolboxes needed) for both ends
of a run: build scenarios with functions instead of writing JSON, and pull the
results back as tables and plots.

```matlab
addpath("matlab")
sc = satflight.newScenario("Polar imager", Drag=true);
sc = satflight.addSatellite(sc, "Imager", satflight.orbitElements(Altitude=550, I="sso"));
path = satflight.saveScenario(sc, "scenarios/user/imager.json");   % opens in the app too
T = satflight.runScenario(path, Duration="1d");      % python -m satflight.batch underneath
satflight.plotGroundTrack(T); satflight.plotElements(T);
```

The simulator still does the physics and the checking: a scenario it refuses
comes back as a MATLAB error with its reason. See [matlab/README.md](matlab/README.md).

**Export a simulation to MATLAB.** Scenarios (Ctrl+O) > *Export MATLAB*
writes what is running as a live script that runs it again inside MATLAB,
with no Python needed. You choose whether it starts at the current moment
(every satellite as it is, with the burns still to come and the rockets on
their pads or in flight) or at the start of the scenario, plus the run length
and sample interval. The script holds the exact starting states, every
scheduled burn, every launch (vehicle, site, target, and the simulator's plan
for it), the force model and propagator, and a MATLAB port of the simulator's
engine ([`satflight/matlab_runtime.m`](satflight/matlab_runtime.m)): the
propagators and forces, the rocket ascent from pad to separation (pitch kick,
gravity turn, closed-loop guidance, staging, fairing, spent stages as objects,
circularization), the launch planner, and the event log (burns, eclipses,
station passes, close approaches, re-entries). It runs and plots the results
and each ascent, tabulates the station passes and each object's time in the
Earth's shadow on a timeline, draws each station's sky with the passes across
it and sums up its coverage, plots each orbit's beta angle to the Sun, lists
the burns carried out with their delta-v and the close approaches,
measures each orbit's decay and the drift of its node and perigee beside J2
theory, shows each orbit transfer (the orbits before and after with each burn
in 3-D and edge-on, the delta-v budget by direction, and the orbit through the
burns), shows the **constellation phasing** of satellites sharing an orbit right after
the run (phase angle, plane and track offsets, a polar diagram of where they
sit, every equator crossing and the repeat cycle's tracks, and with ground-track
keeping each satellite's offset from its tracks and what holding them costs, with
what ESA's precise orbits measured beside a Sentinel-1 run), checks the physics (energy, angular momentum, the size of each force,
and that the integrator conserves what it should over each coast), and plays
the run back twice: the ground track beside the orbits, then the orbits alone
in 3-D, slowing down about each burn (in the Live Editor with playback
controls; either can be saved as a GIF or an MP4 video). Its figures follow
MATLAB's light or dark theme, and it can save them all as 300 dpi PNG and PDF,
and the run and its tables to a MAT-file. You also choose
what the script holds:

- **With a cross-check** (the default): a last section runs the Python
  simulator on the same scenario and compares the two. Positions agree to
  within centimetres to metres over hours, every launch event to the
  millisecond, and the rest of the event log to within an integrator step. It
  needs this folder and Python, and can be switched off in the script.
- **MATLAB only**: just the simulation and its plots, without that section or
  the code behind it. It runs anywhere MATLAB does.

The same export from the command line (add `--no-compare` for MATLAB only):

```bash
python -m satflight.matlab_export scenarios/hohmann_to_geo.json --out hohmann.m --duration 8h
```

The file is in MATLAB's plain-text Live Code format (`.m`, R2025a or later),
which opens in the Live Editor with its headings and inline figures.

## Sentinel-1 precise orbits

The project's goal is to map Sentinel-1A and 1C accurately. The ground truth
is ESA's precise orbit files (POEORB, a few cm accurate): one per satellite
per day, with Earth-fixed state vectors every 10 s. They are kept outside the
repository (about half a GB for the study's eleven months):

```bash
python tools/fetch_poeorb.py            # S1A and S1C, 2025-07-01 to 2026-05-31
python tools/fetch_eop.py               # IERS polar motion and UT1-UTC (~4 MB)
python tools/fetch_space_weather.py     # CelesTrak F10.7 and ap, and NOAA's solar-cycle
                                        # forecast, for NRLMSIS (~3 MB)
python tools/fit_arc.py S1A 2025-07-03 --check 24   # fit a day, fly one more
```

It downloads into `$SATFLIGHT_DATA/poeorb/` (default `~/satflight-data`),
skips days already there and reports days ESA has no file for.
`satflight.poeorb` reads them, refusing any file that fails a check: the
frame, the 10 s spacing, units, quality flags, UT1 and leap seconds, and
velocities against positions. It stitches days into one arc, measures how
well neighbouring days agree, and converts the states into the simulator's
frame at each sample's UT1, taking out polar motion with the IERS table.
Burn windows (`DEGRADED-MANOEUVRE`) are kept and flagged. `satflight.fit`
fits the simulator's forces to a day of it (start state, drag, sunlight
pressure and each burn as an impulse): 1.6 m RMS over a burn-free day at
70x70.

With the data downloaded, **Precise-orbit replay** on the start menu flies
1A and 1C along ESA's recorded orbits for 3-9 July 2025, each beside a twin
started on the same recorded state and flown by the full force model. Select
a twin to watch its radial, along-track and cross-track gap to the truth
(about 30-60 m after a day, then kilometres once the real satellite trims its
orbit and the twin does not). Scenarios can use the same orbit types:
`{"type": "replay", "mission": "S1A", "until": "2025-07-09"}` follows a
recording, `{"type": "precise", "mission": "S1A"}` starts a twin on it. The plan this work followed (EGM2008, fitting, replay,
reports), every step now done, is in
[docs/specs/2026-11-18-sentinel1-poeorb-plan.md](docs/specs/2026-11-18-sentinel1-poeorb-plan.md).

July 2025 to May 2026 is studied in
[docs/analysis/sentinel1/report.md](docs/analysis/sentinel1/report.md),
written by `tools/sentinel1_study.py` (`series` reads the span into daily
mean elements, burns and phasing; `arcs` runs the weekly accuracy arcs;
`report` writes the Markdown and figures from the CSVs). Both satellites hold
their frozen orbit (LTAN 18:00-18:01, i 98.18 deg, e 1.18e-3, argp 90 deg)
and their 12-day, 175-orbit track to about 24 m at the equator, trimming every
3.3 days (median) for about 1 mm/s a day each. 1C flies 176.3 deg behind
1A, not the nominal 180, with its plane 0.25 deg west of 1A's (its node a
minute earlier), which puts it on
1A's tracks to 0.2 km despite the 176 deg: it passes over each of them 6 days
after 1A. The study stops at the end of May 2026: in June ESA moved 1C to
trail by 207 deg, onto other tracks. Fitted to one day of the precise orbit
and flown on, the simulator keeps Sentinel-1 within about 9-10 m along-track
after a day and 23-25 m after three (median RMS over 96 weekly arcs; radial
2-4 m, cross-track 5-13 m); the worst tenth, mostly geomagnetic storm weeks,
reach 100-130 m after three days.

**Phasing, as the project leaves it.**
- The opening scenario (`default.json`) starts 1A and 1C on their measured
  orbits: 1C 176.3 deg behind, its plane 0.25 deg west.
- Ground-track keeping holds each satellite within 50 m of its reference
  tracks, with along-track burns about a week apart. That costs about 1 mm/s
  a day each, the rate ESA's precise orbits show (trims every 3.3 days of
  3.7 mm/s, median).
- Telemetry's PHASING rows show the live phase angle, plane offset and track
  offset.
- `sentinel1_launch.json` flies the pair from Vandenberg into those slots.
- A MATLAB export of either scenario has a phasing section, with ESA's
  measured values beside the run.

The real data stop at May 2026 by choice. The accuracy work closed after the
solid tides, relativity and albedo terms, which brought the median fit over
six arcs from 1.99 to 1.52 m. A three-day error of about 25 m along-track is about
0.0002 deg of phase, and phasing is measured in whole degrees, so more
realism would change no phasing answer.

Contains modified Copernicus Sentinel data.

## Accuracy and validation

The physics is checked by the `pytest` suite, including textbook reference
cases from Vallado's *Fundamentals of Astrodynamics and Applications*
(RV to elements, 40-minute Kepler propagation, GMST, Hohmann transfer), the
numerical integrator against the analytic solution (under 1 m after a day at
tight tolerances), rendezvous and transfers arriving on target under J2, J3,
J4 and drag, event times against 1 s steps,
energy conservation with J2-J4, zonal accelerations against numerical
gradients of the geopotential, J2 nodal regression against theory
(sun-synchronous 0.9856 deg/day), Lambert solutions against propagated
arcs, the Sun's declination at solstice and equinox, launches reaching their
target orbits (to 5 km and 0.05 deg) and launch windows their RAAN, mass and
delta-v bookkeeping through staging, and headless drives of every UI dialog.
See [docs/PHYSICS.md](docs/PHYSICS.md) for the models, equations and the
approximations made.

## References

This project is standalone but draws on the models and conventions of:

- [astropy](https://www.astropy.org) - time scales and reference frames
- [skyfield](https://rhodesmill.org/skyfield/) / [sgp4](https://pypi.org/project/sgp4/) - TLE handling and SGP4
- [REBOUND](https://rebound.readthedocs.io) / REBOUNDx - integrator design (Wisdom-Holman / WHFast splitting, leapfrog, adaptive schemes) and additional-force structure
- D. A. Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed.
- O. Montenbruck & E. Gill, *Satellite Orbits*
- H. D. Curtis, *Orbital Mechanics for Engineering Students*

## Layout

```
satflight/            physics engine (numpy only)
  constants.py        WGS-84 / EGM-96 constants
  timeutil.py         Julian dates, GMST, clock
  frames.py           ECI, ECEF, geodetic, ENU, RSW, VNB
  elements.py         elements <-> state, anomalies, universal Kepler, conics
  forces.py           gravity, J2-J4, C22/S22, drag, Sun, Moon, sunlight pressure, tides, relativity
  earth_radiation.py  the Earth's albedo and infrared pressure (Knocke)
  gravity.py          EGM2008 spherical harmonics to 70x70 (data/egm2008_70.gfc)
  atmosphere.py       exponential table and NRLMSIS 2.1 (pymsis)
  spaceweather.py     CelesTrak's measured F10.7 and ap, for NRLMSIS
  solarforecast.py    the future Sun for NRLMSIS lifetimes: SWPC forecast, then mean cycles
  drag_coefficient.py physical (free-molecular) drag coefficient from NRLMSIS's species
  ephemeris.py        Sun and Moon positions
  eclipse.py          umbra / penumbra
  integrators.py      DOPRI5, RK4, Wisdom-Holman, leapfrog
  maneuvers.py        transfers, Lambert, maneuver objects
  launch.py           launch vehicles, ascent dynamics and guidance, launch windows
  planner.py          turns goals into scheduled burns (transfers, target orbit, rendezvous)
  preview.py          flies planned burns ahead (two-body or the run's forces) for the preview
  analysis.py         J2 rates, footprints, classification, J2-mean propagator
  orbitinfo.py        derived properties for the orbit inspector (apsides, passes, eclipses, LTAN)
  lifetime.py         orbital lifetime under drag, orbit-averaged
  scenario.py         JSON scenarios, presets, Walker constellations
  simulation.py       the engine: propagation, burns, events, history
  batch.py            headless runs and CSV export
  matlab_export.py    the simulation as a MATLAB live script (Scenarios > Export MATLAB)
  matlab_runtime.m    the engine ported to MATLAB, appended to every exported script
  tle.py              TLE parsing (+ optional SGP4)
  poeorb.py           ESA Sentinel-1 precise orbit files: read, check, stitch, to ECI
  eop.py              IERS polar motion and UT1-UTC (finals2000A)
  fit.py              least-squares fit of state, drag, sunlight pressure and burns to a precise arc
  replay.py           the replay and precise-twin orbit types
  study.py            the year study's measurements: revolution means, ground track, phasing, burns, accuracy arcs
  phasing.py          satellites sharing an orbit: phase, plane and track offsets from the node crossings
  keeping.py          ground-track keeping: the along-track burns that hold a repeat orbit on its tracks
  strict.py           strict reading and range checks of scenario input
  ui/                 pygame front end
    app.py            window, main loop, input and time control
    welcome.py        start menu: Sentinel-1 mission, new-simulation setup, open a file, demos
    camera.py         perspective camera, projection and Earth occlusion
    render3d.py       3-D scene: stars, Sun, orbits, trails, satellites, stations
    earth.py          ray-traced, textured and sunlit Earth
    orbitviz.py       orbit-geometry overlay and callout for the selected satellite
    panels.py         top bar, satellite list, right panel, event log, help
    orbitpanel.py     Orbit tab: diagrams, timeline, gauges and property sheet
    launchui.py       Launch and Vehicle dialogs, ascent view
    dialogs.py        add satellite, Walker, maneuver, station, physics, scenarios
    planview.py       the planned maneuver drawn in the view, and its explaining card
    burnnode.py       burn node: shape a burn by dragging handles on the orbit
    groundtrack.py    2-D ground-track map
    plots.py          telemetry time-history plot
    widgets.py        buttons, text fields, choices and the form dialog
    tips.py           hover tips and mouse cursors: parts register what they are as they draw
    background.py     slow work (launch and maneuver previews) off the UI thread, newest request only
    glossary.py       plain-language explanations of every readout
    theme.py          colors, fonts and drawing helpers
scenarios/            example scenarios
matlab/               MATLAB toolkit: build scenarios, run them, plot the results
tools/                scenario and README-picture generators, asset and orbit-file
                      downloaders, selfcheck
tests/                pytest suite
start.py              launcher: sets up numpy and pygame-ce if needed, then starts
Start Satellite Space Flight.bat / .command    double-click launchers (Windows / macOS)
```

## Development

```bash
pip install -r requirements.txt
python -m pytest -q             # the test suite (the UI tests run headless)
python -m ruff check .          # lint: errors, bugs, import order, 100-column lines
python tools/selfcheck.py       # end-to-end check of this installation (--quick: faster)
```

Nothing is meant to fail quietly. Input that cannot be used (a dialog field, a
scenario file, a command-line option) is refused with the reason; a file that
cannot be read or written is reported; anything else is a bug and raises
rather than being caught and hidden. A non-finite state or an integrator step
that cannot meet its tolerance stops the run. The suite checks this from
several sides:

| tests | what they hold |
|---|---|
| `test_strict_inputs.py` | every kind of bad scenario input is refused with its reason |
| `test_fail_loudly.py` | broken states, impossible spans and dropped work raise or are logged |
| `test_ui_fuzz.py` | every option of every dialog, and bad text in every field, submitted and run on |
| `test_ui_sweep.py` | every plot metric and panel for satellites of every scenario, before and after launches and re-entries |
| `test_entry_points.py` | command line, batch runner, assets, fonts, loading and saving |
| `test_matlab.py` | the MATLAB toolkit agrees with the simulator; its own suites pass, exported scripts of every bundled scenario included (when MATLAB is installed) |
| `test_matlab_export.py` | exported live scripts carry the exact starting states, burns and launches (plans and flight states), MATLAB-only ones none of the cross-check, and the MATLAB engine the simulator's constants |
| `test_tools.py` | generated scenarios match the generator, README pictures render, asset checks, selfcheck |
| `test_harness.py` | the suite's own guards: warnings are errors, a hanging test fails with its stack |

Warnings are errors under pytest, and a test that runs past 300 s
(`SATFLIGHT_TEST_TIMEOUT`) fails with the stack where it was stuck.
`tools/selfcheck.py` checks the environment, assets, every scenario file
(including your own in `scenarios/user/`), generator drift, each scenario's
physics (energy where nothing adds or removes any, rejected steps, one long
advance equal to many short ones) and a headless render, printing PASS or FAIL
for each; the exit status is 1 if anything failed.

The code is formatted by hand in a compact style, so `ruff format` is not
used. Scenario files are generated: change `tools/make_scenarios.py` and rerun
it rather than editing the JSON. The pictures in `docs/images/` are too: after a
visible UI change, run `python tools/make_screenshots.py`.

## License

Code: MIT - see [LICENSE](LICENSE).

Bundled data (both public domain): Earth texture from NASA Visible Earth
"Blue Marble" (NASA Goddard Space Flight Center); coastlines from
[Natural Earth](https://www.naturalearthdata.com) 1:110m.
