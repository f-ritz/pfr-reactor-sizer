# PFR Designer
Windows x64 desktop software for sizing and rating tubular reactors.

[Download the installer or portable ZIP](https://github.com/f-ritz/pfr-reactor-sizer/releases/latest). Run PFR-Designer-Setup-x64.exe or extract the full portable archive and open PFRDesigner.exe.

## First run
Select Fogler examples → 5–3, then Solve reactor. Compare Volume with 2.28 m³ in the textbook. The heat data for that exercise are placeholders. For a thermal case select Fogler 11–3. See [benchmark notes](BENCHMARKS.md).

Setup uses SI except for bar absolute, L/s, mm roughness and g/mol gas molecular weight. Size stops at the first target crossing within the length limit. Rate integrates a specified length. Tube diameter is internal. Flows refer to the whole bank.

Use one whitespace-separated row per species. Include zero-flow products. Use the same columns throughout. For example, enter A 1 100 and B 0 100 for a simple isomerization. Reaction heat defaults to Cp correction. Constant ΔH freezes only the heat term in the energy balance. Heat capacities are linear in temperature relative to 298.15 K. Cubic models need all six numeric columns. Use validated single-phase data.

Each reaction uses elementary mass action, with a space between coefficient and species (2 A -> B). Separate equation, Arrhenius prefactor, activation energy and reaction enthalpy by vertical bars. Rate basis is mol reaction per m³ per second. Enter zero activation energy for constant k. Append a positive dimensionless equilibrium constant at 298.15 K for reversible kinetics. Standard states are 1 bar and 1 mol/L. Supply thermodynamically consistent inputs. Check elemental balance independently.

## Models and limits
Based on Fogler, Essentials of Chemical Reaction Engineering, 2nd ed., and Smith, Van Ness, Abbott and Swihart, Introduction to Chemical Engineering Thermodynamics, 8th ed., especially chapters 4 and 14. PR and SRK use the largest vapor root, zero binary interactions, fugacity and numerical enthalpy departure derivatives. No phase stability check or flash. Liquid flow is constant. Darcy friction assumes constant viscosity and conserved mass with laminar and Swamee–Jain turbulent factors, interpolated across transition. No acceleration or choking model. Countercurrent shooting can fail and does not enumerate multiple solutions.

Analysis maximizes net product mol/s over 21 samples. Use Rate mode for length sweeps. Yield and selectivity are unnormalized net molar ratios. Export CSV captures the last successful solution and its inputs. Flowsheet banks use fixed lengths, shared chemistry, pressure and temperature, equal tube counts per branch and an optional outlet recycle fraction. Conversion at internal nodes uses fresh feed and may be negative. Save projects as JSON.

Classic gas calculator retains the original simplified single-reaction models and rough property lookups. Use the main workspace for thermal or real-gas work. Independently verify design results.

## Development
Python 3.12 with Tk. Install requirements.txt, run python main.py and python -m unittest discover -s tests -v. Windows builds use GitHub Actions, PyInstaller and Inno Setup.
