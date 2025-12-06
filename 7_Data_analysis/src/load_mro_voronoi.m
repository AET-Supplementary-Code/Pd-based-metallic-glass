function [indices, neighbor_rows, provenance] = load_mro_voronoi(data, xyz, types, file)
% Align parsed Voronoi atom IDs to the model rows.
% data contains the eight textscan outputs documented in the main script.
% file identifies the source in diagnostics and provenance.

ids = double(data{1});
voronoi_types = double(data{2});
voronoi_xyz = [data{3}, data{4}, data{5}];
n = size(xyz,1);
if numel(ids) ~= n || numel(unique(ids)) ~= n || any(ids <= 0) || any(~isfinite(voronoi_xyz(:)))
    error('MRO:InvalidVoronoiTable', '%s has invalid or missing atom rows.', file);
end

% Allow a global translation and small differences from saving coordinates.
translation = mean(voronoi_xyz,1) - mean(xyz,1);
shifted_xyz = xyz + translation;
distance = sqrt(sum((shifted_xyz - voronoi_xyz).^2,2));
model_to_table = (1:n)';
if any(distance > 5e-5)
    [model_to_table, distance] = knnsearch(voronoi_xyz, shifted_xyz);
end
if any(distance > 5e-5) || numel(unique(model_to_table)) ~= n || ...
        ~isequal(types, voronoi_types(model_to_table))
    error('MRO:VoronoiModelMismatch', ...
        '%s must match the model coordinates (up to a translation) and labels one-to-one.', file);
end

% A positive neighbor is a Voronoi atom ID. Negative entries are box walls.
indices = zeros(n,4);
neighbor_ids = cell(n,1);
for i = 1:n
    row = model_to_table(i);
    index = sscanf(data{6}{row}, '%d,',4);
    if numel(index) ~= 4
        error('MRO:InvalidVoronoiIndex', 'Expected four Voronoi index components at row %d in %s.', row, file);
    end
    indices(i,:) = index.';
    count = double(data{7}(row));
    neighbors = sscanf(data{8}{row}, '%d', count);
    if numel(neighbors) ~= count
        error('MRO:InvalidVoronoiNeighbors', 'Incomplete neighbor list at row %d in %s.', row, file);
    end
    neighbor_ids{i} = neighbors(neighbors>0);
end
[valid, model_rows] = ismember(vertcat(neighbor_ids{:}), ids(model_to_table));
if ~all(valid)
    error('MRO:UnknownNeighbor', 'Unknown positive neighbor ID in %s.', file);
end
neighbor_rows = mat2cell(model_rows, cellfun(@numel, neighbor_ids), 1);
provenance = struct('file', file, 'coordinate_translation', translation, ...
    'max_coordinate_error', max(distance));
end
