function [mean_mass, std_mass] = compute_mro_mass_radius(xyz, masses, radii)
% Average sphere mass.
validateattributes(radii, {'numeric'}, {'vector','real','finite','positive','increasing'});
assert(numel(radii) >= 2, 'Use at least two sphere radii.');
assert(exist('rangesearch', 'file') ~= 0, ...
    'The mass-radius calculation requires Statistics and Machine Learning Toolbox.');
radius_edges = [-inf, radii(:).', inf];
tree = KDTreeSearcher(xyz);
n_centers = size(xyz,1);
mass_by_radius = zeros(n_centers,numel(radii));
batch_size = 512;
for start = 1:batch_size:n_centers
    rows = start:min(start+batch_size-1,n_centers);
    [nearby, dist] = rangesearch(tree, xyz(rows,:), radii(end), 'SortIndices', false);
    for i = 1:numel(rows)
        neighbors = nearby{i}(:);
        other_atom = neighbors ~= rows(i);
        distance = dist{i}(:);
        bins = discretize(distance(other_atom), radius_edges);
        shell_mass = accumarray(bins, masses(neighbors(other_atom)), [numel(radii)+1, 1]);
        mass_by_radius(rows(i),:) = cumsum(shell_mass(1:end-1)).';
    end
end
mean_mass = mean(mass_by_radius,1);
std_mass = std(mass_by_radius,0,1);
end
