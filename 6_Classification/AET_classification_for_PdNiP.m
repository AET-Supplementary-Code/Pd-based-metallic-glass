%% PdNiP atom classification
% Classify PdNiP atoms from a Voronoi .dat file and write a LAMMPS dump.

%% Set paths and classification parameters
addpath('./src')
data_dir = './Input/PdNiP/';  
iter_num = 1;
read_file = fullfile(data_dir, sprintf('PdNiP_iter%d_1.dat', iter_num));
save_file = fullfile(data_dir, sprintf('PdNiP_iter%d.dump', iter_num));

edge_volume_limit = 100;
type3_fraction = 0.18;
target_cn = [13.5, 11.5]; % Type 1 and type 2 coordination centers.
max_iterations = 100;
seed = 701677; % seed   

%% Read the Voronoi table and select type 3 atoms
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));
[coordinates, volume, coordination, neighbor_rows] = read_voronoi_dat(read_file);
is_edge = volume > edge_volume_limit;
[is_type3, target_count] = select_low_coordination_atoms( ...
    coordination, neighbor_rows, is_edge, type3_fraction, []);

%% Assign the remaining interior atoms to types 1 and 2
remaining = ~is_edge & ~is_type3;
atom_type = zeros(size(coordination));
restore_iteration_rng(data_dir, iter_num, seed);
atom_type(remaining) = assign_pdnip_types(coordination(remaining), target_cn, max_iterations);
rng_state = rng;
atom_type(is_type3) = 3;
atom_type(is_edge) = 4;

%% Save the classified atomic model
% Columns are [id type x y z]. Type 4 marks edge atoms.
atom_data = [(1:numel(atom_type))', atom_type, coordinates];
write_classified_dump(save_file, atom_data);
rng_file = fullfile(data_dir, sprintf('PdNiP_iter%d_rng_state.mat', iter_num));
save(rng_file, 'rng_state');
fprintf('PdNiP atoms\n  Type 1 = %d, type 2 = %d, type 3 = %d (target %d), edge = %d\n', ...
    nnz(atom_type == 1), nnz(atom_type == 2), nnz(is_type3), target_count, nnz(is_edge));
fprintf('Saved %s\n', save_file);