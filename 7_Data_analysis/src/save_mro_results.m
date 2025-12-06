function save_mro_results(result, output_dir)
% Export the fit, per-radius averages, and a log-log figure.
if ~isfolder(output_dir)
    mkdir(output_dir);
end
output_base = fullfile(output_dir, ['MRO_mass_radius_' result.sample]);

fig = figure('Color', 'w', 'Position', [100 100 740 500], ...
    'Name', ['MRO mass-radius - ' result.sample]);
ax = axes(fig);
hold(ax, 'on');
r = result;
color = [0.13 0.14 0.17];
marker = 's';
if strcmp(r.sample,'PdSi')
    color = [0.08 0.52 0.25];
    marker = 'o';
end
lower = min(r.std_mass, r.mean_mass * (1-eps));
series = errorbar(ax, r.radii, r.mean_mass, lower, r.std_mass, marker, ...
    'LineStyle','none', 'Color',color, 'MarkerFaceColor',color, ...
    'LineWidth',1.2, 'MarkerSize',5, 'CapSize',5);
fine_r = exp(linspace(log(r.radii(1)),log(r.radii(end)),150));
plot(ax, fine_r, exp(r.log_intercept)*fine_r.^r.dimensionality, ...
    'Color',color, 'LineWidth',1.7);
set(ax, 'XScale','log','YScale','log','FontSize',12,'LineWidth',1,'Box','on', ...
    'TickDir','out','XMinorTick','off','YMinorTick','on');
xlim(ax, [r.radii(1)/1.026, r.radii(end)*1.026]);
xticks(ax, r.radii(1:2:end));
xlabel(ax, ['Radius, r (' char(197) ')']);
ylabel(ax, 'Mean sphere mass, M(r) (amu)');
legend(ax, series, sprintf('%s   D = %.2f', r.sample, r.dimensionality), ...
    'Location','northwest','Box','off');
exportgraphics(fig,[output_base '.png'],'Resolution',250);

n = numel(r.radii);
per_radius = table(repmat(string(r.sample),n,1),r.radii(:),r.mean_mass(:), ...
    r.std_mass(:),r.mass_fit(:),repmat(r.dimensionality,n,1),repmat(r.r_squared,n,1), ...
    'VariableNames',{'Sample','Radius_A','MeanMass_amu','StdMass_amu','FittedMass_amu','D','R2'});
writetable(per_radius,[output_base '.csv']);
end
