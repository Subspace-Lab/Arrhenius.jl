const _FARADAY_PER_MOL = 1.602176634e-19 * 6.02214076e23

"""
    hydrogen_steam_voltage(gas, temperature; hydrogen_pressure, steam_pressure, oxygen_pressure)

Return the reversible voltage in V for the reaction H₂ + ½ O₂ → H₂O(g).
Supply local H₂ and steam partial pressures on the hydrogen side and O₂
partial pressure on the oxygen side, all in Pa at a common temperature in K.
The standard chemical potentials use the ideal gas thermo in `gas`, which
must contain `H2`, `H2O`, and `O2`. Use this for the reversible SOFC voltage
or the reversible voltage required for steam electrolysis at those conditions.
"""
function hydrogen_steam_voltage(gas::Solution, temperature::Real;
        hydrogen_pressure::Real, steam_pressure::Real, oxygen_pressure::Real)
    gas.thermo isa IdealGasThermo ||
        throw(ArgumentError("ideal gas thermochemistry is required"))
    all(value -> isfinite(value) && value > 0,
        (temperature, hydrogen_pressure, steam_pressure, oxygen_pressure)) ||
        throw(ArgumentError("temperature and partial pressures must be positive and finite"))

    hydrogen, steam, oxygen = map(("H2", "H2O", "O2")) do name
        index = findfirst(==(name), gas.species_names)
        isnothing(index) && throw(ArgumentError("gas is missing species $name"))
        return index
    end
    standard = species_thermo(gas.thermo, temperature)
    g_hydrogen = standard.h_RT[hydrogen] - standard.s_R[hydrogen]
    g_steam = standard.h_RT[steam] - standard.s_R[steam]
    g_oxygen = standard.h_RT[oxygen] - standard.s_R[oxygen]
    log_reaction_quotient = log(steam_pressure) - log(hydrogen_pressure) -
        (log(oxygen_pressure) - log(one_atm))/2
    reaction_gibbs_RT = g_steam - g_hydrogen - g_oxygen/2 + log_reaction_quotient
    voltage = -(R/1000) * temperature * reaction_gibbs_RT/(2*_FARADAY_PER_MOL)
    isfinite(voltage) || throw(DomainError(voltage,"nonfinite cell voltage"))
    return voltage
end

"""
    hydrogen_cell_balance(current; electrolyte, faradaic_efficiency=1.0)

Convert a single cell current in A into signed reaction source rates in mol/s.
Positive current splits water, and negative current produces water. Specify
`:pem` for proton transport, `:alkaline` for hydroxide transport, or
`:solid_oxide` for oxide ion transport.

The `hydrogen_side` and `oxygen_side` rates are positive for production and
negative for consumption at the respective electrodes. Water rates follow the
electrode reactions, with steam in a solid oxide cell. The signed
`ion_transfer` rate is positive from the hydrogen side toward the oxygen
side. The supplied Faradaic efficiency sets the fraction of current assigned
to this reaction. These are reaction rates at the electrodes.
"""
function hydrogen_cell_balance(current::Real; electrolyte::Symbol,
        faradaic_efficiency::Real=1.0)
    isfinite(current) || throw(ArgumentError("current must be finite"))
    isfinite(faradaic_efficiency) && 0 <= faradaic_efficiency <= 1 ||
        throw(ArgumentError("faradaic_efficiency must be between zero and one"))
    faradaic_current = current * faradaic_efficiency
    extent = faradaic_current/(2*_FARADAY_PER_MOL)
    if electrolyte === :pem
        water_hydrogen, water_oxygen = zero(extent), -extent
        carrier, charge, transfer = :proton, 1, -2extent
    elseif electrolyte === :alkaline
        water_hydrogen, water_oxygen = -2extent, extent
        carrier, charge, transfer = :hydroxide, -1, 2extent
    elseif electrolyte === :solid_oxide
        water_hydrogen, water_oxygen = -extent, zero(extent)
        carrier, charge, transfer = :oxide, -2, extent
    else
        throw(ArgumentError("electrolyte must be :pem, :alkaline, or :solid_oxide"))
    end
    return (; faradaic_current, hydrogen_side=(H2=extent, H2O=water_hydrogen),
        oxygen_side=(O2=extent/2, H2O=water_oxygen),
        carrier, carrier_charge=charge, ion_transfer=transfer)
end

export hydrogen_steam_voltage, hydrogen_cell_balance
