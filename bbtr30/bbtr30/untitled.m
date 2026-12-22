function errApprox= errore_H1(geom,grad,u)
    
    

    for i=length(geom.pivot.pivot)

        nodes=geom.elements.triangles(i);
        
        [X,Y] = geom.elements.coordinates(nodes,:);
        
        Area= 0.5 * abs( (X(2)-X(1)) * (Y(3)-Y(1)) - (X(3)-X(1)) * (Y(2)-Y(1)) )



u_h_gp = N1*u_h_elem(1) + N2*u_h_elem(2) + N3*u_h_elem(3);

            % 3. Valore esatto nel punto reale 
            u_ex_gp = u_exact(x_real,y_real);  % perché u(x,y) = x
            
            % 4. Componente norma funzione di H1
            L2_part = (u_h_gp - u_ex_gp)^2;