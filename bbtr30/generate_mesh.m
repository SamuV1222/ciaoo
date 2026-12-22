
function geom=generate_mesh(area_value,BC_Values,BC_BoundaryValues,BC_InputVertexValues)

if(~exist('bbtr30.m'))
     addpath('bbtr30')
     disp('bbtr30 added to the path')
end

%----------------------------------------------------------------------------
%
% Triangolazione di un dominio quadrata
% con condizioni di Dirichlet sul bordo
%
%----------------------------------------------------------------------------
%
%  Autore: Stefano Berrone
%  Politecnico di Torino
%
%----------------------------------------------------------------------------

%clc
%clear all

% -------------------------------
% Inserimento dei vertici
% -------------------------------

Domain.InputVertex = [ 0 0;
                       1 0;
                       1 1;
                       0 1];


% ---------------------------------------------
% Definizione del dominio a partire dai Vertici
% ---------------------------------------------

% Dichiaro le variabili per delimitare il dominio
Domain.Boundary.Values = 1:4;
% lato di bordo 1 dal nodo 1 al nodo 2
% lato di bordo 2 dal nodo 2 al nodo 3
% lato di bordo 3 dal nodo 3 al nodo 4
% lato di bordo 4 dal nodo 4 al nodo 1

Domain.Holes.Hole = [];       % non ci sono buchi nel dominio
Domain.Segments.Segment = []; % non ci sono lati forzati nel dominio

% --------------------------------------------------
% Definizione delle condizioni al contorno a partire
% dai Vertici e dai lati di bordo
% --------------------------------------------------

% valori numerici per le condizioni al contorno
BC.Values =BC_Values;

% marker delle condizioni al contorno sui bordi del dominio
% dispari -> Dirichlet; pari -> Neumann
BC.Boundary.Values = BC_BoundaryValues;


% marker dei Vertici iniziali
BC.InputVertexValues =BC_InputVertexValues; % valore nel vertice 
% Questi indici posso essere anche indici ai valori numerici
% contenuti nel vettore BC.Values

BC.Holes.Hole = [];
BC.Segments.Segment = [];



% --------------------------------------------
% Inserimento dei parametri di triangolazione

%non è controllabile il numero di triangoli 


% --------------------------------------------

%mesh standard con triangoli più o meno uguali

RefiningOptions.CheckArea  = 'Y'; %yes
RefiningOptions.CheckAngle = 'N'; %non creare i triangoli con angoli troppo piccoli
RefiningOptions.AreaValue  = area_value; %area massima del triangolo/dimensione triangolo, indice di precisione
RefiningOptions.AngleValue = [];
RefiningOptions.Subregions = [];% pezzi del dominio con più triangoli


% --------------------------------------------
% Creazione della triangolazione e plottaggio
% --------------------------------------------

[geom] = bbtr30(Domain,BC,RefiningOptions);
draw_grid (geom,1);

% --------------------------------------------------
% --------------------------------------------------


% --------------------------------------------------
% Rielaborazione dei prodotti del triangolatore
% per un piu` agevole trattamento delle condizioni
% al contorno
% --------------------------------------------------

geom.elements.coordinates = geom.elements.coordinates(...
				1:geom.nelements.nVertexes,:);
geom.elements.triangles = geom.elements.triangles(...
				1:geom.nelements.nTriangles,:);
geom.elements.borders = geom.elements.borders(...
				1:geom.nelements.nBorders,:);
geom.elements.neighbourhood = geom.elements.neighbourhood(...
				1:geom.nelements.nTriangles,:);

% --------------------------------------------------

j  = 1;
Dj = 1;
for i=1:length(geom.pivot.nodelist)
     if geom.pivot.nodelist(i)==0
        geom.pivot.pivot(i)=j;
        j = j+1;
     else
        geom.pivot.pivot(i)=-Dj;
        Dj = Dj + 1;
     end
end

% --------------------------------------------------

geom.pivot.pivot = transpose(geom.pivot.pivot);

% --------------------------------------------------

% geom.pivot.Di dopo le operazioni seguenti contiene l`indice dei nodi
% di Dirichlet e il corrispondente marker

[X,I] = sort(geom.pivot.Di(:,1));
geom.pivot.Di = geom.pivot.Di(I,:);

clear X I;


end