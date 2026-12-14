%% Initializations 
close all;
clear;

LatticeSize=500;
alpha = 3;
Beta = 0.02;
t_max = 10000;
Area_max  = 40000;
Area_min = 1000;
NumRuns = 100;
SnapshotAreas = Area_min:Area_min:Area_max;   % areas where you store LatticeSnapshots
numSnaps = length(SnapshotAreas);
FractalDimAll = zeros(NumRuns, numSnaps);  % store FD for all runs
%Ensemble loop
for run = 1:NumRuns
times = [];
Area = [];
LatticeSnapshots = {};
Lattice=zeros(LatticeSize,LatticeSize);

% initial cancer seed
Lattice(floor(LatticeSize/2),floor(LatticeSize/2))=1;
t=0;
while t<t_max
    events = {};
    rates = [];
    zero_neighbor_cells = {};
    AA = find(Lattice==1);

    for idx = 1:length(AA)
        cellIdx = AA(idx);
        [i, j] = ind2sub(size(Lattice), cellIdx);
        %getting neighbors and checking how many is empty
        neighbors = get_neighbors(i,j,LatticeSize);
        mask = Lattice(sub2ind(size(Lattice), neighbors(:,1), neighbors(:,2))) == 0;
        empty_neighbors = neighbors(mask, :);
        n_empty = size(empty_neighbors, 1);

        if n_empty > 0
            div_rate = Beta * exp(alpha*n_empty^2/4);

            events{end+1,1} = 'divide';
            events{end,2}   = [i j];
            events{end,3}   = empty_neighbors;
            rates(end+1) = div_rate;

        else
            zero_neighbor_cells{end+1} = [i j];
        end
    end

    if isempty(events)
        break
    end

    total_rate = sum(rates);
    tau = -log(rand) / total_rate;
    t = t + tau;

    if t > t_max
        break
    end

    P = rates / sum(rates);
    u = rand();
    C = cumsum(P);
    chosen_index = find(C >= u, 1);

    event_type      = events{chosen_index, 1};
    cell_pos        = events{chosen_index, 2};
    empty_neighbors = events{chosen_index, 3};

    if strcmp(event_type,'divide')
        if ~isempty(empty_neighbors)
            new_cell_idx = randi(size(empty_neighbors,1));
            new_cell = empty_neighbors(new_cell_idx,:);
            Lattice(new_cell(1), new_cell(2)) = 1;
        end
    end

    for k = 1:length(zero_neighbor_cells)
        Lattice( zero_neighbor_cells{k}(1), zero_neighbor_cells{k}(2) ) = 2;
    end

    Area(end+1) = sum(Lattice(:) ~= 0);
    times(end+1) = t;

    disp(['run = ', num2str(run),',t = ',num2str(t),' Area = ', num2str(Area(end))])

    if mod(Area(end),Area_min)==0
        LatticeSnapshots{end+1} = Lattice;
        if Area(end)==Area_max
            break
        end
    end

end  % while t<t_max

%   FRACTAL DIMENSION CALCULATION FOR SAVED SNAPSHOTS

numSnapsRun = length(LatticeSnapshots);
    for s = 1:numSnapsRun
        L = LatticeSnapshots{s};
        cropped = cropCluster(L);  %called crop cluster
        FractalDimAll(run, s) = boxcount_fd(cropped);   %called fractal dim
    end
end %for run = 1:NumRuns

AvgFD = mean(FractalDimAll,1);     % average over runs
StdFD = std(FractalDimAll,[],1);   % standard deviation
save('df_N_alpha_3_100_avg_cropped_diff_boxsizes.mat',"AvgFD","StdFD","SnapshotAreas")
figure;
errorbar(SnapshotAreas, AvgFD, StdFD, 'o-', 'LineWidth', 2);
xlabel('Cluster Area');
ylabel('Average Fractal Dimension');

%% ----------------- Helper Functions --------------------

function neighbors = get_neighbors(i, j, LatticeSize)
    directions = [-1 0; 1 0; 0 -1; 0 1];
    neighbors = zeros(4,2);
    count = 0;

    for k = 1:4
        ni = i + directions(k,1);
        nj = j + directions(k,2);
        if ni>=1 && ni<=LatticeSize && nj>=1 && nj<=LatticeSize
            count = count + 1;
            neighbors(count,:) = [ni, nj];
        end
    end
    neighbors = neighbors(1:count,:);
end

% Lattice cropping
function cropped = cropCluster(Lattice)
    [rows, cols] = find(Lattice == 1);

    % bounding box of cluster
    rmin = min(rows); 
    rmax = max(rows);
    cmin = min(cols); 
    cmax = max(cols);

    % add padding of 5 on all sides
    pad = 20;
    rmin = max(rmin - pad, 1);
    rmax = min(rmax + pad, size(Lattice,1));
    cmin = max(cmin - pad, 1);
    cmax = min(cmax + pad, size(Lattice,2));

    % crop the region
    cropped = (Lattice(rmin:rmax, cmin:cmax)==1);

end
% box counting 
function D = boxcount_fd(binary_img)

    BW = binary_img > 0;
    [M1, N1] = size(BW);
    minSize = min(M1, N1);

    % --- 12 log-spaced box sizes ---
    sizes = unique(round(logspace(log10(2), log10(minSize/3), 12))); %selecting boxsizes from 2 to minSize/3
    N = zeros(size(sizes));

    % --- Box-counting ---
    for k = 1:length(sizes)
        s = sizes(k);
        r = ceil(M1 / s);
        c = ceil(N1 / s);
        BW2 = false(r, c);

        for i = 1:r
            for j = 1:c
                block = BW((i-1)*s+1 : min(i*s,M1), ...
                           (j-1)*s+1 : min(j*s,N1));
                if any(block(:))
                    BW2(i,j) = true;
                end
            end
        end

        N(k) = sum(BW2(:));
    end

    % --- log-log data ---
    logS = log(sizes);
    logN = log(N);

    % --- automatic middle point selection ---
    % Step 1: exclude first 1–2 and last 1–2 points
    idx = 2:length(sizes)-1;  

    % Step 2: sliding-window linearity check
    window = 9; % target number of points
    best_err = Inf;
    best_idx = idx(1:window);

    for start = 1:length(idx)-window+1
        test_idx = idx(start:start+window-1);
        p = polyfit(logS(test_idx), logN(test_idx), 1);
        fitN = polyval(p, logS(test_idx));
        err = sum((fitN - logN(test_idx)).^2);
        if err < best_err
            best_err = err;
            best_idx = test_idx;
        end
    end

    % --- final fit using automatically chosen points ---
    p_final = polyfit(logS(best_idx), logN(best_idx), 1);
    plot(logS(best_idx), logN(best_idx),'o-')
    D = -p_final(1);

end

