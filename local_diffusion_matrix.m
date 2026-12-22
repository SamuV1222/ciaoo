function [A_diff_loc]=  local_diffusion_matrix (geom, idTriangolo,mu)
%calcolo della matrice di diffusione per un singolo triangolo


%Estrai i nodi dal triangolo
nodi = geom.elements.triangles(idTriangolo,:); %indici dei tre nodi

% Salvo le coordinate di x ed y
x= geom.elements.coordinates(nodi,1);
y= geom.elements.coordinates(nodi,2);

x1 = x(1); y1 = y(1);
x2 = x(2); y2 = y(2);
x3 = x(3); y3 = y(3);

% Calcolo B, det B e inv_BT
B = [x2-x1, x3-x1;
     y2-y1, y3-y1];

detB = det(B);
    
inv_BT = (1/detB) * [y2-y3, y3-y1;
                     x3-x2, x1-x3];

%calcolo l'area del triangolo

Area= 0.5 * abs( (x2-x1) * (y3-y1) - (x3-x1) * (y2-y1) );

% Gradienti triangolo riferimento (costanti)
gradRif = [1 0 -1;
           0 1 -1];

% Gradienti triangolo reale
gradN= inv_BT*gradRif ;

gradN=gradN';

% Calcolo il baricentro
xc=mean(x);
yc=mean(y);

% Valutazione di mu nel baricentro

muT =mu(xc,yc);

% Matrice elementale (3x3)

A_diff_loc= muT *(gradN*gradN.')*Area;


end


