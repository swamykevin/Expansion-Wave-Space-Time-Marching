function figures = plotPrandtlMeyer(results)
%PLOTPRANDTLMEYER Plot flow contours and normalized station changes.

X = results.grid.X;
Y = results.grid.Y;
wallX = results.grid.x;
wallY = results.grid.wallY;
inlet = results.inlet;

fields = {results.flow.Mach, ...
          results.flow.p/inlet.p, ...
          results.flow.T/inlet.T, ...
          results.flow.rho/inlet.rho, ...
          results.flow.u/inlet.V, ...
          results.flow.v/inlet.V};
titles = {'Mach number','Pressure ratio, p/p_1', ...
          'Temperature ratio, T/T_1','Density ratio, \rho/\rho_1', ...
          'Streamwise velocity, u/V_1','Normal velocity, v/V_1'};

figures.flow = figure('Name','Prandtl-Meyer expansion wave', ...
    'Color','w');
layout = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

for fieldIndex = 1:numel(fields)
    nexttile(layout);
    contourf(X,Y,fields{fieldIndex},40,'LineColor','none');
    hold on
    plot(wallX,wallY,'k-','LineWidth',1.8);
    hold off
    axis tight
    box on
    colorbar
    xlabel('x (m)');
    ylabel('y (m)');
    title(titles{fieldIndex});
end
colormap(figures.flow,jet);

figures.diagnostics = figure('Name','Marching diagnostics', ...
    'Color','w');
changes = max(results.diagnostics.normalizedStationChange,realmin);
semilogy(results.diagnostics.x,changes.','LineWidth',1.4);
grid on
xlabel('x (m)');
ylabel('Normalized change between stations');
title('MacCormack space-marching history');
legend('Continuity flux','x-momentum flux','y-momentum flux', ...
    'Energy flux','Location','best');
end
