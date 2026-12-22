function [A_diff,b_diff]=  local_diffusion_matrix_copy (geom, idTriangolo,mu,f)
%calcolo della matrice e del vettore elementare
%per un singolo triangolo

%
%INPUT
%   geom: struttura della mesh(bbtr3.0
%   idTriangolo : indice del triangolo considerato
%   mu: funzione coefficiente (es. @(x,y) 1)
%   f: funzione termine noto (es. @(x,y) 32*(x.*(1-x)+y.*(1-y)))
%
%
%OUTPUT:
%   A: matrice elementale 3x3
%   b: vettore termine noto 3x1
%------------------------------------------------------------------------

%Estrai i nodi dal triangolo
nodi = geom.elements.triangles(idTriangolo,:); %indici dei tre nodi
x= geom.elements.coordinates(nodi,1);
y= geom.elements.coordinates(nodi,2);



%calcolo l'area del triangolo

Area= 0.5 * abs( (x(2)-x(1)) * (y(3)-y(1)) - (x(3)-x(1)) * (y(2)-y(1)) );

%gradienti delle funzioni  di forma(costanti su triangoli)


%gradRif=[1 0 -1 ; 0 1 -1];




beta = [y(2)-y(3);y(3)-y(1);y(1)-y(2)];
gamma= [x(3)-x(2);x(1)-x(3);x(2)-x(1)];

 
gradN= [beta gamma] / (2*Area);


xc=mean(x);
yc=mean(y);

%Valutazione di mu e f al baricentro

muT =mu(xc,yc);
fT = f(xc,yc);


%Matrice elementale (3x3)

A_diff= muT *(gradN*gradN.')*Area;


%vettore dei termini noti (3x1)

b_diff= fT *(Area/3) * ones(3,1);

end



%Punto baricentrico per valutare mu e f

