%=================================PATCH TEST===============================

%clc;
%clear all;

%% =========PRIMO TEST=========
% Definizione funzioni primo test: u(x,y)=x;

% Coefficiente costante
mu =@(x,y) ones(size(x));
beta=[];
sigma=[];

% Termine noto
f = @(x,y) 0;

% Funzione g 
g= @(x,y) ones(size(x));

% Soluzione esatta 
u_exact = @(x,y) x ;  

% Gradiente esatto
grad_exact =@(x,y) [1; 0];

% Condizioni al contorno 
BC_Values= [1.0 0.0 0.0 0.0 0.0 16.0 0.0 0.0 0.0];
BC_BoundaryValues = [2 1 2 3];
BC_InputVertexValues = [3 1 1 3];
accuracy= [0.01, 0.005, 0.0025, 0.00125, 0.000625];

% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy,[],[], BC_Values,BC_BoundaryValues,BC_InputVertexValues, ...
    f,[],mu,[],[],[],[], u_exact,grad_exact,1);
%% =========SECONDO TEST=========


% Coefficiente diffusione
mu_2=@(x,y) ones(size(x));


% Termine noto
f_2=@(x,y) 32*(x.*(1-x)+y.*(1-y));

% Funzione g
g_2=[];

% Soluzione esatta 
u_exact_2=@(x,y) 16*x.*(1-x).*y.*(1-y);

% Gradiente esatto
grad_exact_2 =@(x,y) [16*(1-2*x).*y.*(1-y);
                  16*(1-2*y).*x.*(1-x)];

% Condizioni al contorno 
BC_Values_2 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
BC_BoundaryValues_2 = [1 1 1 1];
BC_InputVertexValues_2 = [1 1 1 1];

accuracy_2= [0.01, 0.005, 0.0025, 0.00125, 0.000625];
valori_dt_2= 1;

test_function(accuracy_2,[],[], BC_Values_2,BC_BoundaryValues_2,BC_InputVertexValues_2, ...
    f_2,[],mu_2,[],[],[],[], u_exact_2,grad_exact_2,1);

%% ========TERZO TEST========

% Coefficient di diffusione
mu_3= @(x,y) ones(size(x));


% Soluzione esatta 
u_exact_3 = @(x,y)  sin(pi*x).*sin(pi*y);

% Gradiente esatto
grad_exact_3 = @(x,y) [pi*cos(pi*x).*sin(pi*y);
                       pi*sin(pi*x).*cos(pi*y)];

% Termine noto
f_3 = @(x,y) 2*pi^2*sin(pi*x).*sin(pi*y);

% Funzione variabile Dirichlet
g_3= [];


% Condizioni al contorno quarto test
BC_Values_3 = [0.0 12.0 0.0 14.0 0.0 16.0 0.0 0.0 0.0];
BC_BoundaryValues_3 = [3 5 7 9];
BC_InputVertexValues_3 = [1 1 1 1];


accuracy_3= [0.01, 0.005, 0.0025, 0.00125, 0.000625];


% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_3,[],[], BC_Values_3,BC_BoundaryValues_3,BC_InputVertexValues_3, ...
    f_3,g_3,mu_3,[],[],[],[], u_exact_3,grad_exact_3,1);


%% ========QUARTO TEST========

% Coefficienti termine diffusivo,convettivo e reattivo
mu_4 = @(x,y) ones(size(x));
beta_4 = @(x,y) [1.0; 0.0];
sigma_4 = @(x,y) 0.5*ones(size(x));

% Soluzione esatta 
u_exact_4 = @(x,y) 16*x.*(1-x).*y.*(1-y);

% Gradiente esatto
grad_exact_4 = @(x,y) [16*y.*(1-y).*(1-2*x); 16*x.*(1-x).*(1-2*y)];

% Termine noto
f_4 = @(x,y) 8*x.^2.*y.^2 - 8*x.^2.*y - 32*x.^2 + 24*x.*y.^2 - 24*x.*y + 32*x - 48*y.^2 + 48*y;

% Funzione variabile Dirichlet
g_4 = [];

% Condizioni al contorno 
BC_Values_4 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
BC_BoundaryValues_4 = [3 1 3 1];
BC_InputVertexValues_4= [1 1 1 1];
accuracy_4= [0.01, 0.005, 0.0025, 0.00125, 0.000625];

% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_4,[],[], BC_Values_4,BC_BoundaryValues_4,BC_InputVertexValues_4, ...
    f_4,g_4,mu_4,beta_4,sigma_4,[],[], u_exact_4,grad_exact_4,1);


%% ========QUINTO TEST========

% Coefficienti termini diffusivo,convettivo,reattivo
mu_5 = @(x,y) ones(size(x));
beta_5 = @(x,y) [0.1; 0.05];
sigma_5 = @(x,y) 0.5;

% Soluzione esatta 
u_exact_5 = @(x,y) sin(2*pi*x).*sin(2*pi*y);

% Gradiente esatto
grad_exact_5 = @(x,y) [2*pi*cos(2*pi*x).*sin(2*pi*y); 2*pi*sin(2*pi*x).*cos(2*pi*y)];

% Termine noto
f_5 = @(x,y) 8*pi^2*sin(2*pi*x).*sin(2*pi*y) ...
            + 0.2*pi*cos(2*pi*x).*sin(2*pi*y) ...
            + 0.1*pi*sin(2*pi*x).*cos(2*pi*y) ...
            + 0.5*sin(2*pi*x).*sin(2*pi*y);

% Funzione variabile Dirichlet
g_5 = [];

% Condizioni al contorno 
BC_Values_5 = [0.0 12.0 0.0 14.0 0.0 16.0 0.0 0.0 0.0];
BC_BoundaryValues_5 = [3 5 7 9];
BC_InputVertexValues_5 = [1 1 1 1];
accuracy_5 = [0.01, 0.005, 0.0025, 0.00125, 0.000625];
valori_dt_5 = 1;

% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_5,[],[], BC_Values_5,BC_BoundaryValues_5,BC_InputVertexValues_5, ...
    f_5,g_5,mu_5_,beta_5,sigma_5,[],[], u_exact_5,grad_exact_5,1);

%% ========SESTO TEST========

% Coefficienti termine diffusivo, convetivo e reattivo 
mu_6   = @(x,y) ones(size(x));
beta_6 = @(x,y) [1.0; 0.0];
sigma_6 = @(x,y) ones(size(x));

% Soluzione esatta 
u_exact_6 = @(x,y) x.^2;

% Gradiente esatto
grad_exact_6 = @(x,y) [2*x; zeros(size(y))];

% Termine noto
f_6 = @(x,y) -2 + 2*x + x.^2;

% Funzione di Dirichlet variabile 
g_6= [];

% Condizioni al contorno
BC_Values_6 = [0.0 0.0 1.0 2.0 0.0 16.0 0.0 0.0 0.0];
BC_BoundaryValues_6 = [2 4 2 1];
BC_InputVertexValues_6 = [1 3 3 1];
                     
accuracy_6=[0.01, 0.005, 0.0025, 0.00125, 0.000625];

% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_6,[],[], BC_Values_6,BC_BoundaryValues_6,BC_InputVertexValues_6, ...
    f_6,g_6,mu_6,beta_6,sigma_6,[],[], u_exact_6,grad_exact_6,1);
%% ========SETTIMO TEST========

%DCR + DIRICHLET VARIABILE 

% Coefficienti termini diffusivo,convettivo,reattivo
mu_7= @(x,y) ones(size(x));
beta_7=@(x,y) [1.0; 0.0];
sigma_7=@(x,y) ones(size(x));

% Soluzione esatta 
u_exact_7 = @(x,y)  sin(pi*x).*y;

% Gradiente esatto
grad_exact_7 = @(x,y)[pi*cos(pi*x).*y; sin(pi*x)];

% Termine noto
f_7 = @(x,y) pi^2*sin(pi*x).*y ...   % -Delta u
            + pi*cos(pi*x).*y ...       % beta*grad u
            + sin(pi*x).*y;            % sigma*u

% Funzione variabile Dirichlet
g_7= @(x,y) sin(pi*x).*y;


% Condizioni al contorno quarto test
BC_Values_7 = [0.0 0.0 0.0 0.0 NaN 0.0 0.0 0.0 0.0];
BC_BoundaryValues_7 = [1 1 5 1];
BC_InputVertexValues_7 = [1 1 1 1];


accuracy_7= [0.01, 0.005, 0.0025, 0.00125, 0.000625];


% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_7,[],[], BC_Values_7,BC_BoundaryValues_7,BC_InputVertexValues_7, ...
   f_7,g_7,mu_7,beta_7,sigma_7,[],[], u_exact_7,grad_exact_7,1);




%% ========OTTAVO TEST ========
%DCR + DIRICHLET VARIABILE + NEUMANN NON OMOGENEO

% Coefficienti termini diffusivo,convettivo,reattivo
mu_8   = @(x,y) ones(size(x));
beta_8 = @(x,y) [1.0; 0.0];
sigma_8 = @(x,y) ones(size(x));

% Soluzione esatta
u_exact_8 = @(x,y) sin(pi*x) + x + y;

% Gradiente esatto
grad_exact_8 = @(x,y)  [pi*cos(pi*x) + ones(size(x)); ones(size(y))];

% Termine noto
f_8= @(x,y) pi^2*sin(pi*x) ...          % -Delta u
            + pi*cos(pi*x) + 1 ...         % beta*grad u
            + sin(pi*x) + x + y;           % sigma*u
% Nessuna g variabile
g_8= @(x,y) sin(pi*x) + x + y;

BC_Values_8 = [0.0 -1.0 1.0 1.0 NaN 0.0 2.0 0.0 0.0];


BC_BoundaryValues_8 = [2 5 4 5];


BC_InputVertexValues_8 = [1 3 7 3];
                     
accuracy_8=[0.01, 0.005, 0.0025, 0.00125, 0.000625];

% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_8,[],[], BC_Values_8,BC_BoundaryValues_8,BC_InputVertexValues_8, ...
    f_8,g_8,mu_8,beta_8,sigma_8,[],[], u_exact_8,grad_exact_8,1);

%% ========NONO TEST (SUPG: TRASPORTO DOMINANTE [1;1])========

% Coefficienti termini diffusivo,convettivo,reattivo
mu_val = 0.00001; 
mu_9   = @(x,y) mu_val * ones(size(x));   
beta_9 = @(x,y) [2.0; 2.0];               
sigma_9 = @(x,y) ones(size(x));           

% Soluzione esatta 
u_exact_9 = @(x,y) sin(5*pi*x) + x + y;

% Gradiente esatto
grad_exact_9 = @(x,y) [5*pi*cos(5*pi*x) + 1; 1];

% Termine noto  
f_9 = @(x,y) mu_val * (25 * pi^2 * sin(5*pi*x)) ...   
            + 2.0 * (5 * pi * cos(5*pi*x) + 1) ...    
            + 2.0 * (1) ...                            
            + 1.0 * (sin(5*pi*x) + x + y);             

g_9 = @(x,y) sin(5*pi*x) + x + y;

% Condizioni al contorno
BC_Values_9 = [0.0 -0.001 1.0 0.001 NaN 0.0 2.0 0.0 0.0];
BC_BoundaryValues_9= [5 5 5 5];
BC_InputVertexValues_9 = [1 3 7 3];   


accuracy_9 = [0.01, 0.005, 0.0025, 0.00125, 0.000625];

% Esecuzione Test
test_function(accuracy_9, [], [], BC_Values_9, BC_BoundaryValues_9, ...
    BC_InputVertexValues_9,f_9, g_9, mu_9, beta_9, sigma_9, [], [], ...
    u_exact_9, grad_exact_9, 1);

%% ========QUATTORDICESIMO TEST (POLINOMIALE- ALTO TRASPORTO)========
% Coefficienti termini diffusivo,convettivo,reattivo
mu_val = 0.00001; 
mu_10 = @(x,y) mu_val * ones(size(x));     
beta_10 = @(x,y) [10.0; 10.0];             
sigma_10 = @(x,y) ones(size(x));           

% 1. Soluzione esatta
u_exact_10 = @(x,y) (x.^8 .* (1-x)) .* (y.^8 .* (1-y));

% 2. Gradiente esatto 
grad_exact_10 = @(x,y) [ (8*x.^7 - 9*x.^8) .* (y.^8 .* (1-y)) ; ...
                         (x.^8 .* (1-x)) .* (8*y.^7 - 9*y.^8) ];

% 3. Termine noto 
f_10 = @(x,y) -mu_val * ( ...
    (56*x.^6 - 72*x.^7) .* (y.^8 .* (1-y)) + ...
    (x.^8 .* (1-x)) .* (56*y.^6 - 72*y.^7) ...
) ... % -mu * Laplaciano
+ 10.0 * ( (8*x.^7 - 9*x.^8) .* (y.^8 .* (1-y)) ) ... 
+ 10.0 * ( (x.^8 .* (1-x)) .* (8*y.^7 - 9*y.^8) ) ... 
+ 1.0 * ( (x.^8 .* (1-x)) .* (y.^8 .* (1-y)) );       

% 4. Condizioni al contorno 
g_10 = @(x,y) zeros(size(x));
BC_Values_10 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0]; 
BC_BoundaryValues_10 = [1 1 1 1]; 
BC_InputVertexValues_10 = [1 1 1 1]; 

accuracy_10 = [0.01, 0.005, 0.0025, 0.00125, 0.000625];

% Esecuzione Test
test_function(accuracy_10, [], [], BC_Values_10, BC_BoundaryValues_10, ...
    BC_InputVertexValues_10, f_10, g_10, mu_10, beta_10, sigma_10, [], [], ...
    u_exact_10, grad_exact_10, 1);

%% ========UNDICESIMO TEST========

% Coefficienti diffusione, reazione, convezione,tempo
mu_11 = @(x,y) ones(size(x));
beta_11 = @(x,y) [1.0; 0.0];
sigma_11 = @(x,y) 0.5*ones(size(x));
rho_11 = @(x,y) ones(size(x));
u_0_11 = true;

% Soluzione esatta 
u_exact_11= @(x,y) 16*x.*(1-x).*y.*(1-y);

% Gradiente esatto
grad_exact_11 = @(x,y) [16*y.*(1-y).*(1-2*x); 16*x.*(1-x).*(1-2*y)];

% Termine noto
f_11 = @(x,y,t) (8*x.^2.*y.^2 - 8*x.^2.*y - 32*x.^2 + 24*x.*y.^2 - 24*x.*y + 32*x - 48*y.^2 + 48*y);

% Funzione variabile Dirichlet
g_11 = [];

% Condizioni al contorno decimo test
BC_Values_11 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
BC_BoundaryValues_11 = [1 1 1 1];
BC_InputVertexValues_11 = [1 1 1 1];
accuracy_11 = 0.000625;
valori_dt_11 = 0.001;
T=0.1;

% Calcolo errori e grafici per l'ordine di convergenza delle norme L2 e H1
test_function(accuracy_11, valori_dt_11, T, BC_Values_11, BC_BoundaryValues_11, ...
    BC_InputVertexValues_11,f_11, g_11, mu_11, beta_11, sigma_11,rho_11,u_0_11, ...
    u_exact_11, grad_exact_11, 2);


%% ========DODICESIMO TEST (TRANSITORIO EQUAZIONE DEL CALORE)========

% Coefficienti termine diffusivo, convettivo,reattivo , tempo
mu_12 = @(x,y) ones(size(x));                
beta_12 = @(x,y) [0.0; 0.0];                 
sigma_12 = @(x,y) zeros(size(x));           
rho_12 = @(x,y) ones(size(x));  

% Inizializzazione             
u_0_12 = true;                             

% Soluzione esatta
u_exact_12 = @(x,y,t) x.*(1-x).*y.*(1-y).*t;

% Gradiente esatto
grad_exact_12 = @(x,y,t) [(1-2*x).*y.*(1-y).*t; ...
                          x.*(1-x).*(1-2*y).*t];

% Termine noto 
f_12 = @(x,y,t) x.*(1-x).*y.*(1-y) + 2*t.*(y.*(1-y) + x.*(1-x));

% Funzione variabile Dirichlet 
g_12 = [];

% Condizioni al bordo
BC_Values_12 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
BC_BoundaryValues_12 = [3 1 3 1];
BC_InputVertexValues_12 = [1 1 1 1];

% Parametri temporali e spaziali
accuracy_12 = 0.01;         
T_12 =1;                 
valori_dt_12 = [1, 0.5, 0.25, 0.125, 0.0625];       


test_function(accuracy_12, valori_dt_12, T_12, BC_Values_12, BC_BoundaryValues_12, ...
    BC_InputVertexValues_12, f_12, g_12, mu_12, beta_12, sigma_12, rho_12, [], ...
    u_exact_12, grad_exact_12, 2);
%% ========TREDICESIMO TEST: CONVERGENZA TEMPORALE========


% Coefficienti diffusione, reazione, convezione,tempo
mu_13 = @(x,y) ones(size(x));
beta_13 = @(x,y) [1.0; 0.0];
sigma_13 = @(x,y) 0.5*ones(size(x));
rho_13 = @(x,y) ones(size(x));
u_0_13 = false;

% Soluzione esatta 
u_exact_13 = @(x,y,t) 16*x.*(1-x).*y.*(1-y).*sin(pi*t);

% Gradiente esatto
grad_exact_13 = @(x,y,t) [16*(1-2*x).*y.*(1-y).*sin(pi*t); ...
                          16*x.*(1-x).*(1-2*y).*sin(pi*t)];

% Termine noto
f_13 = @(x,y,t) 16*x.*(1-x).*y.*(1-y)*pi.*cos(pi*t) ... 
    + 32*sin(pi*t).*(y.*(1-y) + x.*(1-x)) ...          
    + 16*(1-2*x).*y.*(1-y).*sin(pi*t) ...             
    + 8*x.*(1-x).*y.*(1-y).*sin(pi*t);               

% Funzione variabile Dirichlet
g_13 = [];

% Condizioni al contorno undicesimo test
BC_Values_13 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
BC_BoundaryValues_13 = [1 1 1 1];
BC_InputVertexValues_13 = [1 1 1 1];
accuracy_13 = 0.0001;
valori_dt_13 = [1, 0.5, 0.25, 0.125, 0.0625];


T_13 = 2.5;

test_function(accuracy_13, valori_dt_13,T_13, BC_Values_13, BC_BoundaryValues_13, ...
    BC_InputVertexValues_13,f_13, g_13, mu_13, beta_13, sigma_13,rho_13,u_0_13, ...
    u_exact_13, grad_exact_13, 3);

%% ========QUATTORDICESIMO TEST: CONVERGENZA SPAZIO-TEMPO========


% Coefficienti diffusione, reazione, convezione,tempo
mu_14 = @(x,y) ones(size(x));
beta_14 = @(x,y) [1.0; 0.0];
sigma_14 = @(x,y) 0.5*ones(size(x));
rho_14 = @(x,y) ones(size(x));
u_0_14 = false;

% Soluzione esatta 
u_exact_14 = @(x,y,t) 16*x.*(1-x).*y.*(1-y).*sin(pi*t);

% Gradiente esatto
grad_exact_14 = @(x,y,t) [16*(1-2*x).*y.*(1-y).*sin(pi*t); ...
                          16*x.*(1-x).*(1-2*y).*sin(pi*t)];

% Termine noto
f_14 = @(x,y,t) 16*x.*(1-x).*y.*(1-y)*pi.*cos(pi*t) ... 
    + 32*sin(pi*t).*(y.*(1-y) + x.*(1-x)) ...         
    + 16*(1-2*x).*y.*(1-y).*sin(pi*t) ...             
    + 8*x.*(1-x).*y.*(1-y).*sin(pi*t);                

% Funzione variabile Dirichlet
g_14 = [];

% Condizioni al contorno undicesimo test
BC_Values_14 = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
BC_BoundaryValues_14 = [1 1 1 1];
BC_InputVertexValues_14 = [1 1 1 1];
accuracy_14 = 0.0001;
valori_dt_14 = [1, 0.5, 0.25, 0.125, 0.0625];

accuracy_14=[0.004,0.001,0.00025];
valori_dt_14=[0.2,0.1,0.05];

T_14 = 2.5;

test_function(accuracy_14, valori_dt_14,T_14, BC_Values_14, BC_BoundaryValues_14, ...
    BC_InputVertexValues_14,f_14, g_14, mu_14, beta_14, sigma_14,rho_14,u_0_14, ...
    u_exact_14, grad_exact_14, 3);

