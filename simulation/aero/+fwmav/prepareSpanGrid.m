function grid = prepareSpanGrid(Ne,model)
%PREPARESPANGRID Spanwise quadrature stations and their element widths.

grid.Ne = Ne;
grid.dr = model.halfSpan/Ne;
grid.r = ((1:Ne)-0.5)'*grid.dr;
grid.c = fwmav.chordDistribution(grid.r,model);
grid.dA = grid.c*grid.dr;
end
