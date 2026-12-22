function b_e = assemble_element_b(geom, idTriangolo, f, t, mu, beta)
    % Estrai i nodi e coordinate
    nodi = geom.elements.triangles(idTriangolo,:);
    x = geom.elements.coordinates(nodi,1);
    y = geom.elements.coordinates(nodi,2);
    
    % Geometria standard
    Area = 0.5 * abs((x(2)-x(1))*(y(3)-y(1)) - (x(3)-x(1))*(y(2)-y(1)));
    xc = mean(x); yc = mean(y);
    
    % Valutazione f (con gestione robusta degli argomenti)
    if nargin(f) == 2
        fT = f(xc, yc);
    else
        fT = f(xc, yc, t);
    end
    
    % Parte Standard (Galerkin) - comune a entrambi i casi
    b_galerkin = fT * (Area/3) * ones(3,1);
    
    % Valutazione coefficienti nel baricentro
        betaT = beta(xc,yc);
        muT   = mu(xc,yc);
        norm_beta = norm(betaT);

        % --- PROTEZIONE CONTRO SINGOLARITÀ ---
        % Se il vento è trascurabile, b_e è solo la parte Galerkin
        if norm_beta < 1e-12
            b_e = b_galerkin;
            return;
        end
        % -------------------------------------

        % Recuperiamo i gradienti per la direzione del vento
        B = [x(2)-x(1), x(3)-x(1); y(2)-y(1), y(3)-y(1)];
        inv_BT = (1/det(B)) * [y(2)-y(3), y(3)-y(1); x(3)-x(2), x(1)-x(3)];
        gradRif = [1 0 -1; 0 1 -1];
        gradN = inv_BT * gradRif; 

        % Calcolo parametro di stabilizzazione tau_E
        hE = sqrt(Area);
        Pe_E = (norm_beta * hE) / (2 * muT);
        tau_E = min(Pe_E, 1) * (hE / (2 * norm_beta)) * (1/3);
        
        % Contributo SUPG al termine noto: f * tau * (beta \cdot \nabla v)
        % Nota: gradN è 2x3, betaT' * gradN è 1x3
        b_supg = fT * tau_E * (betaT' * gradN)' * Area;
        
        % Risultato finale stabilizzato
        b_e = b_galerkin + b_supg;
end