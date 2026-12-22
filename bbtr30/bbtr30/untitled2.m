 
BC_Values= [1.0 0.0 0.0 0.0 0.0 16.0 0.0 0.0 0.0];
BC_BoundaryValues = [2 1 2 3];
BC_InputVertexValues = [3 1 1 3];
area=0.005;

geom = generate_mesh(area,BC_Values,BC_BoundaryValues , BC_InputVertexValues);
%%
geom.pivot.pivot
