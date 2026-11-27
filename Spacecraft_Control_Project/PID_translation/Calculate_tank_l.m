function mass_tank = calculate_tank(m_fuel_tot)

    rho_fuel = 800;     % Densité du carburant (kg/m^3)
    rho_mat = 8000;     % Densité du matériau du réservoir (kg/m^3)
    thick_tank = 0.005;  % Épaisseur du réservoir (m)

    % Masse de carburant totale
    m_tot = m_fuel_tot;

    % Calcul du diamètre du réservoir supposé sphérique
    diameter = 2 * (3 / (4 * pi) * m_tot / rho_fuel)^(1/3)

    % Calcul de la masse du réservoir (volume de la coque * densité matériau)
    volume_tank = (4/3) * pi * ((diameter/2 + thick_tank)^3 - (diameter/2)^3);
    mass_tank = volume_tank * rho_mat;
end


%calculate_tank(20);