function [g_val] = gfunction(geom,BC_Values,j_glob,g)
%%

x=geom.elements.coordinates(j_glob,1);
y=geom.elements.coordinates(j_glob,2);
markerDiNodes=geom.pivot.nodelist(j_glob);
if isnan(BC_Values(markerDiNodes))
   g_val=g(x,y);
else
   g_val=BC_Values(markerDiNodes);
end
end





