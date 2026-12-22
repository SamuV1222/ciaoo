function test_function(accuracy,valori_dt,T, BC_Values,BC_BoundaryValues, ...
    BC_InputVertexValues, f, g, mu,beta,sigma,rho,u_0, u_exact,grad_exact, error_evaluation)



switch error_evaluation
    case 1 
        
        n=length(accuracy);
        tl=length(valori_dt);
        % inizializzo gli errori e il lato max
        errori_h1 = zeros(1,n);
        errori_L2 = zeros(1,n);
        x_values = zeros(1,n);
        cont = 1;
        
        for i = 1:n
            area = accuracy(i);
            % genera la mesh
            geom = generate_mesh(area,BC_Values,BC_BoundaryValues , BC_InputVertexValues);
            
            u=solver_fem(geom,BC_Values,f,g,mu,beta,sigma,rho,u_0,tl,[],[]);
            
    
            %Estraiamo la dimensione della soluzione 
    
            N_t=size(u,2);      
      
            %Inizializziamo u come vettore o come matrice 
    
            u_h = zeros(geom.nelements.nVertexes, N_t);
            deg = geom.pivot.pivot(:,1) > 0;
            
            %Assegniamo i valori corretti
            for k = 1:N_t
                u_h(deg, k) = u(:, k);
                for idx = 1:size(geom.pivot.Di, 1)
                    node = geom.pivot.Di(idx, 1);
                    marker = geom.pivot.Di(idx, 2);
                    if isnan(BC_Values(marker))
                        x = geom.elements.coordinates(node, 1);
                        y = geom.elements.coordinates(node, 2);
                        u_h(node, k) = g(x, y);
                    else
                        u_h(node, k) = BC_Values(marker);
                    end
                end
            end    

            % Calcola il lato massimo per ogni mesh
            x2 = geom.elements.coordinates(geom.elements.borders(:,2),1);
            x1 = geom.elements.coordinates(geom.elements.borders(:,1),1);
            y2 = geom.elements.coordinates(geom.elements.borders(:,2),2);
            y1 = geom.elements.coordinates(geom.elements.borders(:,1),2);
        
            l_max = max(sqrt((x2-x1).^2 + (y2-y1).^2));
            x_values(cont) = l_max;
            
            %  errore L2
            errori_L2(cont)= compute_L2_error(geom,u_h,u_exact);
         
            %  errore h1
            errori_h1(cont) = compute_H1_error(geom,u_h,grad_exact);
        
            cont=cont+1;
        end
        
        error_printer(geom,x_values,N_t,errori_L2,errori_h1,u_h)

    case 2 

        tl=length(valori_dt);
        errori_h1 = zeros(1,tl);
        errori_L2 = zeros(1,tl);
        x_values = zeros(1,tl);
        cont = 1;

        % Discretizzazione in tempo
        intervalli = cell(1, tl);
        
    
        % Generating intervals
        for i = 1:tl
            intervalli{i} = 0:valori_dt(i):T;
        end
        
       
           
        % genera la mesh
        geom = generate_mesh(accuracy,BC_Values,BC_BoundaryValues,BC_InputVertexValues);
    
        for t = 1:tl
            % Definiamo la discretizzazione in tempo
            intervallo = intervalli{t};
            
            delta_t = valori_dt(t);
            x_values(cont)=delta_t;
    
            % Calcoliamo la soluzione
            u=solver_fem(geom,BC_Values,f,g,mu,beta,sigma,rho,u_0,tl,intervallo,delta_t);
            
            %Estraiamo la dimensione della soluzione 
            N_t=size(u,2);      
            
            %Inizializziamo u come vettore o come matrice 
            u_h = zeros(geom.nelements.nVertexes, N_t);
            deg = geom.pivot.pivot(:,1) > 0;
                
            %Assegniamo i valori corretti
               for k = 1:N_t
                u_h(deg, k) = u(:, k);
                    for idx = 1:size(geom.pivot.Di, 1)
                        node = geom.pivot.Di(idx, 1);
                        marker = geom.pivot.Di(idx, 2);
                        if isnan(BC_Values(marker))
                            x = geom.elements.coordinates(node, 1);
                            y = geom.elements.coordinates(node, 2);
                            u_h(node, k) = g(x, y,t);
                        else
                            u_h(node, k) = BC_Values(marker);
                        end
                    end
                end
            
    
            %  errore L2
            errori_L2(cont)= compute_L2_error(geom,u_h,u_exact,T);
            
            %  errore h1
            errori_h1(cont) = compute_H1_error(geom,u_h,grad_exact,T);
        
            cont=cont+1;
        end
    
        error_printer(geom,x_values,N_t,errori_L2,errori_h1,u_h)

    case 3
        
        n=length(accuracy);
        tl=length(valori_dt);
        matrix_h1 = zeros(n,tl);
        intervalli = cell(1, tl);
        
        
         % Generating intervals
        for i = 1:tl
            intervalli{i} = 0:valori_dt(i):T;
        end
    
        for i = 1:n
            area = accuracy(i);

            % genera la mesh
            geom = generate_mesh(area,BC_Values,BC_BoundaryValues , BC_InputVertexValues);
    
            for j=1:tl

                % Definiamo la discretizzazione in tempo
                intervallo = intervalli{j};
            
                delta_t = valori_dt(j);
    
                % calcola la soluzione FEM
                
                u=solver_fem(geom,BC_Values,f,g,mu,beta,sigma,rho,u_0,j,intervallo,delta_t);
        
                %Estraiamo la dimensione della soluzione 
        
                N_t=size(u,2);      
          
                %Inizializziamo u come vettore o come matrice 
        
                u_h = zeros(geom.nelements.nVertexes, N_t);
                deg = geom.pivot.pivot(:,1) > 0;
                
                %Assegniamo i valori corretti
                   for k = 1:N_t
                        u_h(deg, k) = u(:, k);
                        for idx = 1:size(geom.pivot.Di, 1)
                            node = geom.pivot.Di(idx, 1);
                            marker = geom.pivot.Di(idx, 2);
                            if isnan(BC_Values(marker))
                                x = geom.elements.coordinates(node, 1);
                                y = geom.elements.coordinates(node, 2);
                                u_h(node, k) = g(x, y);
                            else
                                u_h(node, k) = BC_Values(marker);
                            end
                        end
                    end 
                % errore h1
                matrix_h1(i,j) = compute_H1_error(geom,u_h,grad_exact,T);
            
         end
    end
   spacetime_printer(matrix_h1,valori_dt,geom,u_h)
end






