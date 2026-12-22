function err_L2=compute_L2_error (geom, u_h,u_exact,T)
    
    err_L2 = 0;
    nTri=geom.nelements.nTriangles;
    

    for idTriangle=1:nTri
        
        % Nodi dell'elemento
        nodes= geom.elements.triangles(idTriangle,:);
        
        coords= geom.elements.coordinates(nodes,:);
        

       

        % Valori della funzione approssimata sui nodi
        u_h_elem= u_h(nodes,end);
        
        
        % Punti di quadratura e pesi
        [points, weight] = get_gauss_points(5);
        
        % Calcola B e detB una volta per l'elemento
        x1 = coords(1,1); y1 = coords(1,2);
        x2 = coords(2,1); y2 = coords(2,2);
        x3 = coords(3,1); y3 = coords(3,2);
        
        B = [x2-x1, x3-x1;
             y2-y1, y3-y1];

        detB = abs(det(B));

        % Integrale sull'elemento
        for gp=1:length(weight)
            
            % Coordinate del punto di Gauss nel riferimento
            xi=points(gp,1);
            eta=points(gp,2);
       
            % Trasformazione al triangolo reale
            x_real = x1 + (x2-x1)*xi + (x3-x1)*eta;
            y_real = y1 + (y2-y1)*xi + (y3-y1)*eta; 
                
            % Valore di u_h nel punto di Gauss 
            N1 = 1 - xi - eta;
            N2 = xi;
            N3 = eta;
            u_h_gp = N1*u_h_elem(1) + N2*u_h_elem(2) + N3*u_h_elem(3);
    
            % Valore esatto nel punto reale
            if nargin(u_exact) == 2
                u_ex_gp = u_exact(x_real,y_real);
            else 
                u_ex_gp = u_exact(x_real,y_real,T);
            end
    
                       
            % Contributo all'integrale
            err_L2 = err_L2 + (u_h_gp - u_ex_gp)^2 * weight(gp) * detB;             
        end
    end
            
        err_L2 = sqrt(err_L2);
   end
        