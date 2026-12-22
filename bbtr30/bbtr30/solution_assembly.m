function [U] = solution_assembly(geom,u)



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
