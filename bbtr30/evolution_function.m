function [U] = evolution_function( geom,BC_Values,A_glob,B_glob,u,mu,beta,sigma,f,g, ...
    intervallo, delta_t)

N_dof=max(geom.pivot.pivot);
% Assemblo la matrice temporale della soluzione

U_t_matrix= zeros(N_dof,length(intervallo));
U_t_matrix(:,1)=u;

for n = 2:length(intervallo) %qui avanzo in tempo fino ad arrivare a tN = T
    t_n = intervallo(n);
    
    % aggiorna il termine noto al tempo corrente
    b_n =assembla_b_globale(geom, BC_Values,mu,beta,sigma,f, g, t_n);

    U_t_matrix(:,n) = (B_glob + delta_t*A_glob) \ (B_glob*U_t_matrix(:,n-1) + delta_t*b_n);
end    

U=U_t_matrix;

end 