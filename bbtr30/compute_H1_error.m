function err_H1 = compute_H1_error(geom, u_h,grad_exact_func,T)

    err_H1 = 0;
    nTri=geom.nelements.nTriangles;
    

    for idTriangle =1:nTri
        % Nodi dell'elemento
        nodes = geom.elements.triangles(idTriangle, :);
        coords = geom.elements.coordinates(nodes,:);
        
        % Gradiente elemento di riferimento
        gradRif = [-1 1 0; -1 0 1];
        
        % Valori della funzione approssimata sui nodi
        u_h_elem = u_h(nodes,end);

        % Punti di quadratura e pesi
        [gauss_points, weights] = get_gauss_points(5); % ordine 5 come da slide
        
        % Calcola B e detB una volta per l'elemento
        x1 = coords(1,1); y1 = coords(1,2);
        x2 = coords(2,1); y2 = coords(2,2);
        x3 = coords(3,1); y3 = coords(3,2);
        
        B = [x2-x1, x3-x1;
             y2-y1, y3-y1];

        detB = abs(det(B));

        inv_BT = inv(B');
       
        % Integrale sull'elemento
        for gp = 1:length(weights)
            % Coordinate del punto di Gauss nel riferimento
            xi = gauss_points(gp, 1);
            eta = gauss_points(gp, 2);
            
            % Trasformazione al triangolo reale
            x_real = x1 + (x2-x1)*xi + (x3-x1)*eta;
            y_real = y1 + (y2-y1)*xi + (y3-y1)*eta;

           
            % Gradiente elemento reale
            gradN= (inv_BT)*gradRif;
           
            % Gradiente funzione u_h nell'elemento reale
            grad_u_h_real = gradN * u_h_elem;
            
            % Calcolo gradiente esatto 
             if nargin(grad_exact_func) == 2
                grad_exact= grad_exact_func(x_real,y_real);
             else
                grad_exact= grad_exact_func(x_real,y_real,T);
             end

            % Differenza tra gradiente di u_h e di u_exact
            diff_grad = grad_u_h_real - grad_exact;
            
            % Componente seminorma di H1
            H1_part = dot(diff_grad, diff_grad);

            % Somma norma della funzione e norma del gradiente
            err_H1 = err_H1 + ...
                             weights(gp) * detB *  H1_part;
        end
    end
    err_H1 = sqrt(err_H1);
end