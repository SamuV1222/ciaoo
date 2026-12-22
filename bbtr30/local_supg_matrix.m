function [A_supg_loc] = local_supg_matrix(geom, idTriangolo, mu, beta, sigma)
% Estrai i nodi dal triangolo
nodi = geom.elements.triangles(idTriangolo,:); 

% Coordinate x ed y
x = geom.elements.coordinates(nodi,1);
y = geom.elements.coordinates(nodi,2);

% Calcolo B, det B e inv_BT
B = [x(2)-x(1), x(3)-x(1); y(2)-y(1), y(3)-y(1)];
detB = det(B);
inv_BT = (1/detB) * [y(2)-y(3), y(3)-y(1); x(3)-x(2), x(1)-x(3)];

% Area del triangolo
Area = 0.5 * abs(detB);

% Calcolo il baricentro per i coefficienti
xc = mean(x); yc = mean(y);

% Valutazione dei coefficienti
muT    = mu(xc,yc);
betaT  = beta(xc,yc);
sigmaT = sigma(xc,yc);

% --- PROTEZIONE CONTRO SINGOLARITÀ ---
norm_beta = norm(betaT);

% Se il vento è nullo o trascurabile, la stabilizzazione non serve
% e evitaliamo la divisione per zero che causa il warning
if norm_beta < 1e-12
    A_supg_loc = zeros(3,3);
    return;
end
% -------------------------------------

% Calcolo del parametro tau_E
hE = sqrt(Area); 
Pe_E = (norm_beta * hE) / (2 * muT); 
tau_E = min(Pe_E, 1) * (hE / (2 * norm_beta)) * (1/3);

% Gradienti funzioni di forma
gradRif = [1 0 -1; 0 1 -1];
gradN = inv_BT * gradRif; 

% Proiezione lungo il vento: beta * grad_phi
b_grad_phi = betaT' * gradN;

% Costruzione della matrice
A_supg_loc = zeros(3,3);
for i = 1:3
    for j = 1:3
        % Termine Trasporto: (beta * grad u_j) * (tau * beta * grad v_i)
        term_trans = tau_E * b_grad_phi(j) * b_grad_phi(i);
        
        % Termine Reazione: (sigma * u_j) * (tau * beta * grad v_i)
        term_react = tau_E * sigmaT * (1/3) * b_grad_phi(i);
        
        A_supg_loc(i,j) = (term_trans + term_react) * Area;
    end
end
end