function m_fuel = calculate_fuel_bis(T_x, List_Tx, List_Time, List_X, Bool, Limit_X)

    % Constantes
    g0 = 9.80665;              % Gravité standard (m/s²)

    % Caractéristiques des propulseurs
    Thrust = [0.1, 1, 5, 22, 50, 200];  
    Isp = [209, 231, 253, 255, 255, 234];  

    % Calcul du nombre de propulseurs pour atteindre T_x
    N_prop = zeros(1, length(Thrust));
    Rem_X = T_x;
    for i = length(Thrust):-1:1
        N_prop(i) = floor(Rem_X / Thrust(i));
        Rem_X = rem(Rem_X, Thrust(i));
    end

    % Calcul du débit massique équivalent
    mass_flow_x = sum((Thrust .* N_prop) ./ (Isp * g0));

    % Préparation des données
    List_thrust_abs = abs(List_Tx);
    Time = List_Time;
    X = List_X;

    % Création du masque logique selon le mode Bool
    if ~Bool
        mask = (X >= -Limit_X) & (X <= Limit_X);
    else
        mask = (X < -Limit_X) | (X > Limit_X);
    end

    % S'assurer que mask est une colonne
    mask = mask(:);

    % Détection des blocs TRUE (segments à intégrer)
    d = diff([0; mask; 0]);      % Ajout de padding
    starts = find(d == 1);       % début de bloc true
    ends   = find(d == -1) - 1;  % fin de bloc true

    % Affichage debug (facultatif)
    disp(['Début des segments : ', num2str(starts')]);
    disp(['Fin des segments   : ', num2str(ends')]);

    % Intégration sur les segments détectés
    n_segments = length(starts);
    integrales = zeros(n_segments, 1);

    for i = 1:n_segments
        idx = starts(i):ends(i);
        integrales(i) = trapz(Time(idx), List_thrust_abs(idx));
        fprintf('Segment %d : intégrale = %.6f\n', i, integrales(i));
    end

    % Intégrale totale
    integ = sum(integrales);

    % Masse de carburant consommée
    m_fuel = integ * mass_flow_x / T_x;

end
%calculate_fuel_bis(250,out.Thrustout.Data,out.Thrustout.Time,out.X.Data,true,3)