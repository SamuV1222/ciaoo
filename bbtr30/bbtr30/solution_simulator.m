%u=@(x,y) 16*x.*(1-x).* y.*(1-y);

nVertexes= geom.nelements.nVertexes;

U=zeros(nVertexes,1);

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



T=geom.elements.triangles;
X= geom.elements.coordinates(:,1);
Y= geom.elements.coordinates(:,2);
trisurf(T,X,Y,U)

