function result = analyze_mro_sample(model, types, voronoi_data, sample, radii, min_solute_atoms, voronoi_file)
% Analyze arrays read by the main script and fit log M vs log r.
% model: 3 x N or N x 3 coordinates in angstroms; types: N element labels.
% voronoi_data: eight textscan columns from the refined DumpAna table.
% voronoi_file: source filename recorded in the result provenance.
validateattributes(types, {'numeric'}, {'vector','integer','positive','finite'});
types = double(types(:));
validateattributes(model, {'numeric'}, {'2d','real','finite','nonempty'});
if isequal(size(model), [3, numel(types)])
    xyz = double(model.');
elseif isequal(size(model), [numel(types), 3])
    xyz = double(model);
else
    error('MRO:SizeMismatch', '%s coordinates do not match the atom type vector.', sample);
end

switch sample
    case 'PdNiP'
        atomic_masses = [106.42; 58.69; 30.973; 106.42]; % Pd, Ni, P, surface.
        solute_type = 3;
    case 'PdSi'
        atomic_masses = [106.42; 28.086; 106.42];        % Pd, Si, surface.
        solute_type = 2;
    otherwise
        error('MRO:UnknownSample', 'Unknown sample: %s.', sample);
end
surface_type = solute_type + 1;
assert(all(types <= surface_type), 'Unexpected atom type in %s.', sample);
motifs = [0 3 6 0; 0 4 4 0; 0 4 4 1; 0 2 8 0];

[indices, neighbor_rows, provenance] = load_mro_voronoi(voronoi_data, xyz, types, voronoi_file);
clusters = connect_mro_motifs(xyz, types, indices, neighbor_rows, motifs, solute_type);
retain = [clusters.solute_count] > min_solute_atoms;
if ~any(retain)
    error('MRO:NoLargeDomains', '%s has no MRO domains with more than %d solute atoms.', sample, min_solute_atoms);
end

% Pool atoms of the retained domains before centering spheres on them.
included_rows = unique(vertcat(clusters(retain).atom_rows));
masses = atomic_masses(types(included_rows));
[mean_mass, std_mass] = compute_mro_mass_radius(xyz(included_rows,:), masses, radii);
assert(all(mean_mass > 0), 'Use radii with nonzero mean sphere mass for the log-log fit.');
coefficients = polyfit(log(radii(:)), log(mean_mass(:)), 1);
mass_fit = exp(polyval(coefficients, log(radii)));
residuals = log(mean_mass(:)) - log(mass_fit(:));
total = sum((log(mean_mass(:)) - mean(log(mean_mass(:)))).^2);
r_squared = 1 - sum(residuals.^2)/total;

result = struct('sample', sample, 'radii', radii(:).', 'mean_mass', mean_mass, ...
    'std_mass', std_mass, 'mass_fit', mass_fit, 'dimensionality', coefficients(1), ...
    'log_intercept', coefficients(2), 'r_squared', r_squared, 'clusters', clusters, ...
    'retained_clusters', find(retain), 'included_rows', included_rows, ...
    'atomic_masses_by_type', atomic_masses, 'surface_atom_count', nnz(types(included_rows) == surface_type), ...
    'motifs', motifs, 'min_solute_atoms', min_solute_atoms, 'voronoi_source', provenance);
end
