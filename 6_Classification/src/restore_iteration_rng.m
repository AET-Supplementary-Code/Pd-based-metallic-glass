function restore_iteration_rng(data_dir, iter_num, initial_draws_to_skip)
% Initialize round 1, or restore the state saved at the end of the previous round.
if iter_num == 1
    rng(0, 'twister');
    rand(initial_draws_to_skip, 1);
    return;
end

previous_rng_file = fullfile(data_dir, sprintf('PdNiP_iter%d_rng_state.mat', iter_num - 1));
assert(isfile(previous_rng_file), 'Run iteration %d first to save its random state: %s', ...
    iter_num - 1, previous_rng_file);
previous = load(previous_rng_file, 'rng_state');
rng(previous.rng_state);
end
