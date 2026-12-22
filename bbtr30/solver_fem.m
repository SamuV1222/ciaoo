
function [u] = solver_fem(geom,BC_Values,f,g,mu,beta,sigma,rho,u_0,N_t,intervallo,delta_t)
  
% Interpreta il numero di parametri inseriti
    if isempty(g), g = @(x,y) 1; end              % Dirichlet costante
    if isempty(mu), mu = @(x,y) 0; end            % Solo termine noto
    if isempty(beta), beta = @(x,y) [0; 0]; end   % Nessun trasporto
    if isempty(sigma), sigma = @(x,y) 0; end      % Nessuna reazione
    if isempty(rho), rho = @(x,y) 0; end          % Problema ellittico
    if isempty(u_0), u_0= false; end              % Nessuna condizione iniziale
    if isempty(N_t), N_t=1; end                  % Discretizzazione spaziale
    

% Numero triangoli all'interno della mesh
nTri= geom.nelements.nTriangles;

% Numero GdL
N_dof= max(geom.pivot.pivot);


%Inizializzo vettori per costruire la matrice sparsa
rowIndex =[];
colIndex =[];
valsA=[];
valsB=[];
     
for idTriangolo =1:nTri
    
    %Calcolo matrice di diffusione   
    A_diff = local_diffusion_matrix(geom, idTriangolo, mu);
    
    % Calcolo matrice di trasporto
    A_trans =local_transport_matrix(geom,idTriangolo,beta);

    % Calcolo matrice di reazione
    A_react= local_reaction_matrix(geom,idTriangolo,sigma);
    
    % Calcolo della correzione (SUPG)
    A_supg = local_supg_matrix(geom, idTriangolo, mu, beta, sigma);
    
    % Calcolo matrice temporale 
    B_time =local_time_matrix(geom,idTriangolo,rho);
   
     % Assemblaggio matrici complete
    
    A_e= A_diff + A_react+ A_trans + A_supg;
        
  
    B_e=B_time;
    
    % Estraggo i nodi globali del triangolo E  
    nodi_glob= geom.elements.triangles(idTriangolo,:);
    
    
    %Ciclo sui vertici locali del triangolo (i=1,...,3)
    for i=1:3
        i_glob=nodi_glob(i);
        i_dof= geom.pivot.pivot(i_glob);
       
        % Aggiorno la matrice globale
        if i_dof > 0
            
            % Valuto la posizione degli altri nodi 
            for j =1:3
                j_glob = nodi_glob(j);
                j_dof= geom.pivot.pivot(j_glob);
    
                if j_dof >0
                    %aggiorno i vettori per la matrice sparsa 
                    rowIndex =[rowIndex, i_dof];
                    colIndex = [colIndex,j_dof];
                    valsA=[valsA,A_e(i,j)];
                    valsB = [valsB, B_e(i,j)];
           
                end
            end
        end
   end
end
% creo la matrice sparsa 
A_glob = sparse(rowIndex, colIndex, valsA, N_dof,N_dof);
B_glob = sparse(rowIndex, colIndex, valsB, N_dof,N_dof);

b_glob=assembla_b_globale(geom, BC_Values, mu,beta,sigma,f, g);
% Solution instant 0


if ~ u_0 
    
    u=A_glob  \ b_glob;
else
    u = zeros(N_dof, 1);
   
end
   
    %uso un metodo di avanzamento in tempo per ogni intervallo dell'array
    if N_t > 1 

       u = evolution_function(geom,BC_Values,A_glob,B_glob,u,mu,beta,sigma,f,g, ...
                intervallo,delta_t);
    else 
        if u_0
            u = evolution_function(geom,BC_Values,A_glob,B_glob,u,mu,beta,sigma,f,g, ...
                intervallo,delta_t);
        end
        
    end
        
end

