function atom_type = assign_pdnip_types(coordination, target_cn, max_iterations)
% Assign remaining PdNiP atoms by CN-dependent probabilities, then move
% atoms between types to bring the mean CNs closer to the target centers.

%% Assign types in input order using the caller's random stream
weights = exp(-abs(coordination - target_cn));
probability_type1 = weights(:, 1) ./ (weights(:, 1) + weights(:, 2));
is_type1 = rand(numel(coordination), 1) < probability_type1;
type1_atoms = find(is_type1);
type2_atoms = find(~is_type1);

%% Refine the mean coordination of both types
% Append each moved atom so ties in min/max retain the original ordering.
stop_tolerance = 0.2;
move_tolerance = 0.1;
for iteration = 1:max_iterations
    % Both adjustments use the means at the start of the iteration.
    type1_mean = mean(coordination(type1_atoms));
    type2_mean = mean(coordination(type2_atoms));
    if abs(type1_mean - target_cn(1)) < stop_tolerance && ...
            abs(type2_mean - target_cn(2)) < stop_tolerance
        break;
    end

    if type1_mean < target_cn(1) - move_tolerance && ~isempty(type2_atoms)
        [~, index] = max(coordination(type2_atoms));
        type1_atoms(end+1) = type2_atoms(index); %#ok<AGROW>
        type2_atoms(index) = [];
    elseif type1_mean > target_cn(1) + move_tolerance && ~isempty(type1_atoms)
        [~, index] = min(coordination(type1_atoms));
        type2_atoms(end+1) = type1_atoms(index); %#ok<AGROW>
        type1_atoms(index) = [];
    end

    if type2_mean < target_cn(2) - move_tolerance && ~isempty(type1_atoms)
        [~, index] = min(coordination(type1_atoms));
        type2_atoms(end+1) = type1_atoms(index); %#ok<AGROW>
        type1_atoms(index) = [];
    elseif type2_mean > target_cn(2) + move_tolerance && ~isempty(type2_atoms)
        [~, index] = max(coordination(type2_atoms));
        type1_atoms(end+1) = type2_atoms(index); %#ok<AGROW>
        type2_atoms(index) = [];
    end
end

atom_type = ones(size(coordination));
atom_type(type2_atoms) = 2;
end
