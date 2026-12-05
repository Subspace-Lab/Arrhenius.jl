# Hydrogen cells

Use [`hydrogen_steam_voltage`](@ref) for the reversible voltage of an
ideal-gas hydrogen/steam solid oxide cell. Supply the partial pressures
at the electrodes. A reversible voltage is evaluated at the specified
local composition and temperature.

~~~julia
using Arrhenius

gas = CreateSolution("mechanism/h2o2.yaml")
voltage = hydrogen_steam_voltage(gas, 1000.0;
    hydrogen_pressure=0.7one_atm, steam_pressure=0.3one_atm,
    oxygen_pressure=0.21one_atm)

rates = hydrogen_cell_balance(-100.0; electrolyte=:solid_oxide)
fuel_feed = 0.010  # mol/s of H₂
fuel_utilization = -rates.hydrogen_side.H2 / fuel_feed
~~~

[`hydrogen_cell_balance`](@ref) uses the Faradaic current to account for
the H₂, O₂, water, and ion streams at both electrodes. Positive current
means electrolysis. The charge carrier and the electrode water rates follow
the selected proton, hydroxide, or oxide-ion reaction. The water phase is
steam for a solid oxide cell and liquid for the low-temperature cells in
this accounting. Currents and rates are per cell. For PEM and alkaline
cells the reversible voltage additionally requires liquid-water activity,
and operating voltages require kinetic and transport losses.

The gas reference is [Cantera's solid oxide fuel cell example](https://cantera.org/3.2/examples/python/kinetics/sofc.html).
The three electrolysis half-reactions are tabulated by the
[U.S. Department of Energy](https://www.energy.gov/cmei/fuels/hydrogen-production-electrolysis).
