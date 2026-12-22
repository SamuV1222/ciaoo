%SURFACE SIMULATOR

U_verificata=@(x,y) 16*x.*(1-x).*y.*(1-y);

%Salvo il numero di triangoli

T=geom.elements.triangles;

%Salvo le coordinate dei vertici

X= geom.elements.coordinates(:,1);
Y= geom.elements.coordinates(:,2);

%Salvo il numero dei vertici

nVertexes= geom.nelements.nVertexes;

%Inizializzo il vettore della soluzione u

U=zeros(nVertexes,1);

%Sovrascrivo nei vertici interni i valori calcolati

for i = 1:nVertexes
    i_dof = geom.pivot.pivot(i);
    if i_dof > 0  % nodo interno
        U(i) = u(i_dof);
        fprintf("Valore soluzione al nodo %d :%f\n",i,U(i));
    else
        marker= geom.pivot.Di(-i_dof,2);
        U(i) = BC.Values(marker);
        fprintf("Valore soluzione al nodo %d :%f\n",i,U(i));

    end
end


U_2=U_verificata (X,Y);
U_confronto = [U_2,U]

figure(1);
trisurf(T,X,Y,U)

figure(2);
trisurf(T,X,Y,U_2)

