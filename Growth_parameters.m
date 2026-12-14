%% Initializations 
close all;
clear;

LatticeSize = 500;
alpha = 0.5;        % Neighbor inhibition strength (try values 1–3)
Beta = 0.02;        % Base division rate
t_max = 10000;
Area_max = 20000;
NumRuns = 100;

%% Preallocate storage for all runs 
n_all     = zeros(NumRuns,Area_max);
MSD_all   = zeros(NumRuns,Area_max);
Area_all  = zeros(NumRuns,Area_max);
times_all = zeros(NumRuns,Area_max);

%% Main simulation loop
for run = 1:NumRuns

    Lattice = zeros(LatticeSize, LatticeSize);
    Lattice(floor(LatticeSize/2), floor(LatticeSize/2)) = 1;

    t = 0;
    n     = zeros(1, Area_max);
    MSD   = zeros(1, Area_max);
    Area  = zeros(1, Area_max);
    Rg    = zeros(1, Area_max);
    times = zeros(1, Area_max);

    % Precompute distance-squared grid
    [x, y] = meshgrid(0:(LatticeSize-1), 0:(LatticeSize-1));
    x = x - x(floor(LatticeSize/2), floor(LatticeSize/2));
    y = y - y(floor(LatticeSize/2), floor(LatticeSize/2));
    Sqrr = (x.^2 + y.^2);

    count = 1;
    while t < t_max

        events = {};
        rates = [];
        zero_neighbor_cells = {};

        AA = find(Lattice == 1); %

        n(count) = sum(Lattice(:) == 1);
        Area(count) = sum(Lattice(:) ~= 0);
        SqrrTemp = Sqrr;
        SqrrTemp(Lattice ~= 1) = 0;
        MSD(count) = sum(SqrrTemp(:)) / n(count);
        Rg(count)  = sqrt(MSD(count));
        times(count) = t;
        
        % Collect events & rates (ABM)
        for idx = 1:length(AA)
            cellIdx = AA(idx);
            [i, j] = ind2sub(size(Lattice), cellIdx);

            neighbors = get_neighbors(i, j, LatticeSize);

            mask = Lattice(sub2ind(size(Lattice), neighbors(:,1), neighbors(:,2))) == 0;
            empty_neighbors = neighbors(mask, :);
            n_empty = size(empty_neighbors, 1);

            if n_empty > 0
                div_rate = Beta*exp(alpha*n_empty^2/4);
                events{end+1,1} = 'divide';
                events{end,2}   = [i j];
                events{end,3}   = empty_neighbors;
                rates(end+1) = div_rate;
            else
                zero_neighbor_cells{end+1} = [i j];
            end
        end %for idx = 1:length(AA)

        if isempty(events)
            break
        end

        total_rate = sum(rates);
        tau = -log(rand) / total_rate;
        t = t + tau;

        if t > t_max
            break
        end

        % Calculate probabilities & choose dividing cell randomly according to these probabilities 
        P = rates / total_rate;
        C = cumsum(P);
        chosen_index = find(C >= rand(), 1);

        event_type = events{chosen_index, 1};
        cell_pos = events{chosen_index, 2};
        empty_neighbors = events{chosen_index, 3};

        % Apply event
        if strcmp(event_type, 'divide')
            if ~isempty(empty_neighbors)
                new_cell_idx = randi(size(empty_neighbors,1));
                new_cell = empty_neighbors(new_cell_idx,:);
                Lattice(new_cell(1), new_cell(2)) = 1;
            end
        end

        % Inactivate zero-neighbor cells
        for k = 1:length(zero_neighbor_cells)
            Lattice(zero_neighbor_cells{k}(1), zero_neighbor_cells{k}(2)) = 2;
        end
        [floor(run),floor(t),floor(Area(count))]
        if Area(count)==Area_max
            break
        end
        count = count + 1;
    end  % while t < t_max

    %% Store results 
    n_all(run, 1:count)     = n(1:count);
    MSD_all(run, 1:count)   = MSD(1:count);
    Area_all(run, 1:count)  = Area(1:count);
    times_all(run, 1:count) = times(1:count);

end %for run = 1:NumRuns

%% Averages across runs
t_avg   = mean(times_all, 1);
n_avg   = mean(n_all, 1);
MSD_avg = mean(MSD_all, 1);
Rg_avg  = sqrt(MSD_avg);
Area_avg = mean(Area_all, 1);
%Roughness = n_avg ./ sqrt(Area_avg);
save('datafile_alpha_0.5_A_20k_100avg.mat',"MSD_avg","Rg_avg","n_avg","Area_avg","t_avg")
%% Neighbor function
function neighbors = get_neighbors(i, j, LatticeSize)
    directions = [-1 0; 1 0; 0 -1; 0 1];
    neighbors = zeros(4,2);
    count2 = 0;

    for k = 1:4
        ni = i + directions(k,1);
        nj = j + directions(k,2);

        if ni >= 1 && ni <= LatticeSize && nj >= 1 && nj <= LatticeSize
            count2 = count2+1;
            neighbors(count2,:) = [ni, nj];
        end
    end

    neighbors = neighbors(1:count2,:);
end