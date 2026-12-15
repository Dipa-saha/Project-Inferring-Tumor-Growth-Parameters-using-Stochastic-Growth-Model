%% Initializations 
close all;
clear;

LatticeSize=500;
alpha = 0.5;
Beta = 0.02;
t_max = 10000;
NumRuns = 100;
Area_max = 10000;
%Ensemble loop
for run = 1:NumRuns
times = [];
Area = [];

Lattice=zeros(LatticeSize,LatticeSize);

% initial cancer seed
Lattice(floor(LatticeSize/2),floor(LatticeSize/2))=1;
t=0;
%count=1;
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

    disp(['run = ', num2str(run),' Area = ', num2str(Area(end))])

    if Area(end)==Area_max
        LatticeSnapshots = Lattice;
            break
    end
        figure(20)
        imagesc(Lattice)
        %imagesc(Lattice==1)
        axis off;
        colormap([206, 212, 218; 188, 75, 81;91, 142, 125]/255)  % black for 0, red for 1, green for 2
        %colormap([0 0 0;1 1 1])
        xlim([150,350]); ylim([150,350]);
        drawnow
end  % while t<t_max
    
        L = LatticeSnapshots;
        cropped = cropCluster(L);  %called crop cluster
          figure(50);
          imshow(cropped)
   

        folder = 'C:\Users\...........\alpha_3\pictures_10k_cropped';
        filename = sprintf('test_conf%d.png', run);
        fullPath = fullfile(folder, filename);
        imwrite(cropped, fullPath);
end         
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
    %Lattice = L;
    % find cluster (value == 1)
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

