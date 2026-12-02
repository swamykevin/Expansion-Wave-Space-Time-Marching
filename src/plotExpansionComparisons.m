function figs = plotExpansionComparisons(T,spaceSol,timeSol,cfg)
%PLOTEXPANSIONCOMPARISONS Trend, contour, and residual figures.

figs = gobjects(0);
figs(end+1) = trendFigure(T,'expansionAngleDeg','M1', ...
    'Expansion angle (deg)','Downstream state versus expansion angle',cfg);
figs(end+1) = trendFigure(T,'M1','expansionAngleDeg', ...
    'Upstream Mach number, M_\infty','Downstream state versus upstream Mach',cfg);
contourLimits = sharedContourLimits(spaceSol,timeSol);
figs(end+1) = plotSixExpansionContours( ...
    spaceSol,cfg,'Space marching contours',contourLimits);
figs(end+1) = plotSixExpansionContours( ...
    timeSol,cfg,'Pseudo-time marching contours',contourLimits);

figs(end+1) = figure('Visible',cfg.output.figureVisibility,'Color','w', ...
    'Name','Residual histories');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact')
nexttile; plotResidualPanel(spaceSol)
nexttile; plotResidualPanel(timeSol)
end

function fig = trendFigure(T,xField,groupField,xLabelText,mainTitle,cfg)
prefixes = {'M2','p2p1','T2T1','rho2rho1'};
labels = {'M_2','p_2/p_1','T_2/T_1','\rho_2/\rho_1'};
fig = figure('Visible',cfg.output.figureVisibility,'Color','w','Name',mainTitle);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl,mainTitle)
for q = 1:4
    nexttile; hold on
    grouping = unique(T.(groupField)).';
    colors = lines(numel(grouping));
    for ig = 1:numel(grouping)
        group = grouping(ig);
        idx = T.(groupField)==group;
        xAll = T.(xField);
        [x,order] = sort(xAll(idx));
        theoryAll = T.([prefixes{q},'Theory']);
        spaceAll = T.([prefixes{q},'Space']);
        timeAll = T.([prefixes{q},'Time']);
        theory = theoryAll(idx);
        space = spaceAll(idx);
        time = timeAll(idx);
        theory = theory(order); space = space(order); time = time(order);
        plot(x,theory,'-','Color',colors(ig,:),'LineWidth',1.5, ...
            'DisplayName',sprintf('Theory, %s=%.1f',groupField,group))
        plot(x,space,'o--','Color',colors(ig,:),'LineWidth',1.0, ...
            'DisplayName',sprintf('Space, %s=%.1f',groupField,group))
        plot(x,time,'s:','Color',colors(ig,:),'LineWidth',1.1, ...
            'DisplayName',sprintf('Pseudo-time, %s=%.1f',groupField,group))
    end
    grid on; box on
    xlabel(xLabelText); ylabel(labels{q})
    if q==1; legend('Location','eastoutside'); end
end
end

function plotResidualPanel(sol)
R = max(sol.diagnostics.normalizedChange,realmin);
coordinate = sol.diagnostics.coordinate;
if strcmp(sol.method,'Space marching')
    coordinate = coordinate/max(sol.X(:));
    xLabelText = 'x/L';
else
    xLabelText = 'Pseudo-time iteration';
end
semilogy(coordinate,R.','LineWidth',1.2)
grid on; box on
xlabel(xLabelText)
ylabel('Normalized conservative update')
title([sol.method,' residuals'])
legend('Continuity','x-momentum','y-momentum','Energy','Location','best')
end
