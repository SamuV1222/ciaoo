function b_glob = assembla_b_globale(geom, BC_Values,mu,beta,sigma, f,g, t)
    if  nargin < 8 || isempty(t), t = 0; end
    N_dof = max(geom.pivot.pivot);
    b_glob = zeros(N_dof, 1);
    
    % ciclo sui triangoli
    for idTriangolo = 1:geom.nelements.nTriangles
        b_e = assemble_element_b(geom, idTriangolo, f,t,mu,beta);
        
        A_e = local_diffusion_matrix(geom, idTriangolo, mu) + ...
              local_reaction_matrix(geom, idTriangolo, sigma) + ...
              local_transport_matrix(geom, idTriangolo, beta) + ...
              local_supg_matrix(geom, idTriangolo, mu, beta, sigma);
       

        nodi_glob = geom.elements.triangles(idTriangolo,:);

        for i = 1:3
            i_dof = geom.pivot.pivot(nodi_glob(i));
            if i_dof > 0
                b_glob(i_dof) = b_glob(i_dof) + b_e(i);
                for j = 1:3
                    j_dof = geom.pivot.pivot(nodi_glob(j));
                    if j_dof <= 0
                        g_val = gfunction(geom, BC_Values, nodi_glob(j), g);
                        b_glob(i_dof) = b_glob(i_dof) - A_e(i,j)*g_val;
                    end
                end
            end
        end
    end
    
    % Neumann
    for idx = 1:length(geom.pivot.Ne)
        border=geom.pivot.Ne(idx,1);
        i_glob = geom.elements.borders(border,1);
        j_glob = geom.elements.borders(border,2);
        i_dof = geom.pivot.pivot(i_glob,1);
        j_dof = geom.pivot.pivot(j_glob,1);
        x1 = geom.elements.coordinates(i_glob,1);
        x2 = geom.elements.coordinates(j_glob,1);
        y1 = geom.elements.coordinates(i_glob,2);
        y2 = geom.elements.coordinates(j_glob,2);
        l = sqrt((x2-x1)^2 + (y2-y1)^2);
        h = BC_Values(geom.pivot.Ne(idx,2));
        
        if i_dof > 0, b_glob(i_dof) = b_glob(i_dof) + h*l/2; end
        if j_dof > 0, b_glob(j_dof) = b_glob(j_dof) + h*l/2; end
    end
end