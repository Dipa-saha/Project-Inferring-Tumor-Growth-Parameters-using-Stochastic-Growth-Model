%% Initializations 
close all;
clear;

LatticeSize=500;
alpha = 2.092;       % Inferred alpha value
Beta = 0.0067;       % Base division rate
t_max = 20000;
Area_max = 100617;   % Baseline lesion area
NumRuns=1;
for run=1:NumRuns
Area  = zeros(1, Area_max);
times = zeros(1, Area_max);

Lattice=zeros(LatticeSize,LatticeSize);
Lattice(floor(LatticeSize/2),floor(LatticeSize/2))=1;
t=0;
count = 1;
while t<t_max
    events = {};
    rates = [];
    zero_neighbor_cells = {};
    AA=find(Lattice==1);
    Area(count) = sum(Lattice(:) ~= 0);
    times(count) = t;
    
        for idx = 1:length(AA)
            cellIdx = AA(idx);
            [i, j] = ind2sub(size(Lattice), cellIdx);
            
                neighbors = get_neighbors(i,j,LatticeSize);
                mask = Lattice(sub2ind(size(Lattice), neighbors(:,1), neighbors(:,2))) == 0;
                empty_neighbors = neighbors(mask, :);
                n_empty = size(empty_neighbors, 1);
                % Division event (only if at least one empty neighbor)
                if n_empty > 0
                    
                    div_rate = Beta*exp(alpha*n_empty^2/4);
                    % Append to events and rates
                    events{end+1,1} = 'divide';
                    events{end,2}   = [i j];
                    events{end,3}   = empty_neighbors;
                    rates(end+1) = div_rate;
                else
                      zero_neighbor_cells{end+1} = [i j];
                end  %n_empty > 0
            
        end  %idx = 1:length(AA)
     if isempty(events)
       break
     end %isempty(events)
    total_rate = sum(rates);
    tau = -log(rand) / total_rate;    
    t = t + tau;
    if t> t_max
        break
    end  %t> t_max
    % rates is a numeric array
    P = rates / sum(rates);
    u = rand();               % uniform in [0,1]
    C = cumsum(P);
    chosen_index = find(C >= u, 1);
    event_type       = events{chosen_index, 1};  
    cell_pos         = events{chosen_index, 2};  
    empty_neighbors  = events{chosen_index, 3};  
       if strcmp(event_type,'divide')
        if ~isempty(empty_neighbors)
            new_cell_idx = randi(size(empty_neighbors,1));
            new_cell = empty_neighbors(new_cell_idx,:);
            Lattice(new_cell(1), new_cell(2)) = 1;
        end
       end
       % After event is applied:
       for k = 1:length(zero_neighbor_cells)
          Lattice( zero_neighbor_cells{k}(1), zero_neighbor_cells{k}(2) ) = 2;
       end
        [floor(run),floor(t),floor(Area(count))]     
        figure(20)
        imagesc(Lattice)
        axis off;
        colormap([206, 212, 218; 188, 75, 81;91, 142, 125]/255)  % black for 0, red for 1, green for 2
        drawnow
        if Area(count)==Area_max
            break
        end
        count = count + 1;
end %t<t_max
end %for run=1:NumRuns
save("case2_100617_2.092.mat","t","Area_max","alpha")

function neighbors = get_neighbors(i, j, LatticeSize)
    directions = [-1 0; 1 0; 0 -1; 0 1];
    neighbors = zeros(4,2);  
    count = 0;

    for k = 1:4
        ni = i + directions(k,1);
        nj = j + directions(k,2);

        if ni >= 1 && ni <= LatticeSize && nj >= 1 && nj <= LatticeSize
            count = count + 1;
            neighbors(count,:) = [ni, nj];
        end
    end

    neighbors = neighbors(1:count,:);  
end