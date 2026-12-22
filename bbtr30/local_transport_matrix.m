function [A_trans]=  local_transport_matrix (geom, idTriangolo,beta)
%calcolo della matrice di trasporto per un singolo triangolo

%Estrai i nodi dal triangolo
nodi = geom.elements.triangles(idTriangolo,:); %indici dei tre nodi

% Salvo le coordinate di x ed y
x= geom.elements.coordinates(nodi,1);
y= geom.elements.coordinates(nodi,2);

x1 = x(1); y1 = y(1);
x2 = x(2); y2 = y(2);
x3 = x(3); y3 = y(3);


% Calcolo B,detB e inv_BT
B = [x2-x1, x3-x1;
     y2-y1, y3-y1];

detB = det(B);
    
inv_BT = (1/detB) * [y2-y3, y3-y1;
                     x3-x2, x1-x3];

%calcolo l'area del triangolo
Area= 0.5 * abs( (x2-x1) * (y3-y1) - (x3-x1) * (y2-y1) );

% Calcolo il baricentro
xc=mean(x); yc=mean(y);

% Valuto beta nel baricentro
betaT=beta(xc,yc);

% Gradienti triangolo riferimento (costanti)
gradRif = [1 0 -1;
           0 1 -1];

% Gradienti triangolo reale
grad_phi= inv_BT*gradRif ;   % vettore 2x3
    
% Calcolo il prodotto scalare tra beta e il gradiente 
beta_dot_grad = betaT' * grad_phi ; % Vettore 3x1: 
    
% Matrice di trasporto (forma chiusa per beta costante)
A_trans = (Area/3) * ones(3,1) * beta_dot_grad;
