function [A_react_loc]=  local_reaction_matrix (geom, idTriangolo,sigma)
%calcolo della matrice di reazione per un singolo triangolo

%Estrai i nodi dal triangolo
nodi = geom.elements.triangles(idTriangolo,:); %indici dei tre nodi
x= geom.elements.coordinates(nodi,1);
y= geom.elements.coordinates(nodi,2);

% Salvo le coordinate di x ed y
x1 = x(1); y1 = y(1);
x2 = x(2); y2 = y(2);
x3 = x(3); y3 = y(3);

% Calcolo l'area del triangolo
Area= 0.5 * abs( (x2-x1) * (y3-y1) - (x3-x1) * (y2-y1) );

% Calcolo il baricentro
xc=mean(x);
yc=mean(y);

% Valuto sigma nel baricentro
sigmaT=sigma(xc,yc);

% Matrice di reazione (forma chiusa):
A_react_loc = (Area*(sigmaT/12)) * [2, 1, 1; 1, 2, 1; 1, 1, 2];
end


