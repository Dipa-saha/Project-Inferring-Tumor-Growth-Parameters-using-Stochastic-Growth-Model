% Folder containing your images
folderPath = '........';  
imageFiles = dir(fullfile(folderPath, '**', '*.png'));
nFiles = length(imageFiles);

predicted = strings(1,nFiles);
alpha_predicted = zeros(1,nFiles);
gamma_predicted = zeros(1,nFiles);
fractalDimensions = zeros(1,nFiles);
% Loop over all images
for i = 1:nFiles
    i
    filename = fullfile(imageFiles(i).folder, imageFiles(i).name);
    img = imread(filename);
BW = img;
[height, width] = size(BW);
minSize = min(height, width);

% --- 12 log-spaced box sizes ---
sizes = unique(round(logspace(log10(2), log10(minSize/3), 12))); %selecting box sizes from 2 to minSize/3
N = zeros(size(sizes));

    % --- Box-counting ---
    for k = 1:length(sizes)
        s = sizes(k);
        r = ceil(height / s);
        c = ceil(width / s);
        BW2 = false(r, c);

        for ii = 1:r
            for jj = 1:c
                block = BW((ii-1)*s+1 : min(ii*s,height), ...
                           (jj-1)*s+1 : min(jj*s,width));
                if any(block(:))
                    BW2(ii,jj) = true;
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
    fractalDimensions(i) = -p_final(1);
   
    % alpha prediction
    a1 = 1.0229;
    b1 = 0.1482;
    alpha_predicted(i) = (1/b1) * log(fractalDimensions(i) / a1);
    % gamma prediction
     a2=-0.021;
     b2=0.481;
     gamma_predicted(i) = a2*(alpha_predicted(i) )+ b2;
end %i = 1:nFiles

%% Categorize predictions
category = strings(1,nFiles);
for i = 1:nFiles
    if alpha_predicted(i) <1
        category(i) = "Slow";
    elseif alpha_predicted(i) <2
        category(i) = "Moderate";
    else
        category(i) = "Fast";
    end
end
predicted = category;  % Save predicted classes
%% true alpha
true_alpha=[0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2,2.1,2.2,2.3,2.4,2.5,2.6,2.7,2.8,2.9,3];
numPerBlock = 100;
alpha_actual = repelem(true_alpha, numPerBlock); 
save("alpha_gamma_predicted.mat","fractalDimensions","gamma_predicted","alpha_predicted","alpha_actual")
%% Confusion Matrix with proper shading 
actual = strings(1,nFiles);
for i = 1:nFiles
    if alpha_actual(i) <1
        actual(i) = "Slow";
    elseif alpha_actual(i) <2
        actual(i) = "Moderate";
    else
        actual(i) = "Fast";
    end
end
classLabels = {'Fast','Moderate','Slow'};

% --- Compute confusion matrix ---
C = confusionmat(actual, predicted, 'Order', classLabels);
C_percent = 100 * C ./ sum(C,2);  % row-normalized

% --- Accuracy ---
accuracy = sum(diag(C)) / sum(C(:));
fprintf('Accuracy = %.2f%%\n', accuracy * 100);

% --- Plot manually ---
figure;
hold on;
[nRows, nCols] = size(C);

% Base RGB colors (normalized 0-1)
diagRGB = [5, 130, 202] / 255;     % blueish
offdiagRGB = [231, 143, 142] / 255;  % reddish

% Max values for scaling
Cmax_diag = max(diag(C));
offVals = C(~eye(nRows));
Cmax_off = max(offVals);
minShade = 0.2;  % minimum intensity for visibility
maxShade = 1;    % maximum intensity for visibility

for i = 1:nRows
    for j = 1:nCols
        if i == j
            shade = C(i,j)/Cmax_diag;
            finalShade = minShade + (1 - minShade) * shade; 
            color = (1 - finalShade) * [1 1 1] + finalShade * diagRGB; 
        else
            shade = C(i,j)/Cmax_off;
            finalShade = minShade + (1 - minShade) * shade;
            color = (1 - finalShade) * [1 1 1] + finalShade * offdiagRGB; 
        end
        
        % Draw rectangle
        rectangle('Position',[j-0.5, i-0.5, 1, 1], 'FaceColor', color, 'EdgeColor','k');
        
        % Add counts + percentages
        text(j, i, sprintf('%d\n(%.1f%%)', C(i,j), C_percent(i,j)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontSize',28, 'Color','black','FontName','Times new Roman');
    end
end
set(gca,'YDir','reverse');

axis equal tight;
set(gca, 'XTick', 1:nCols, 'XTickLabel', classLabels);
set(gca, 'YTick', 1:nRows, 'YTickLabel', classLabels);
xlabel('Predicted class');
ylabel('Real class');
title(sprintf('Accuracy = %.2f%%', accuracy*100));
%colorbar for alpha
colormap([1 1 1]);   % keep white
caxis([0 3]);        % 3 rows → scale to 0..3
cc = colorbar('eastoutside');
% Place ticks exactly at row edges
cc.Ticks = [0 1 2 3];
cc.TickLabels = {'0','1','2','3'};
%c.Label.String = 'Alpha';
hold off;
%% --- Custom colorbar ---
nColors = 256;  % smooth gradient

% Diagonal colormap: white → diagRGB
diagCmap = (1 - linspace(minShade,maxShade,nColors)').*ones(nColors,3) + ...
            linspace(minShade,maxShade,nColors)'.*diagRGB;

% Off-diagonal colormap: white → offdiagRGB
offCmap = (1 - linspace(minShade,maxShade,nColors)').*ones(nColors,3) + ...
           linspace(minShade,maxShade,nColors)'.*offdiagRGB;

% Combine both for illustration (for colorbar)
combinedCmap = [diagCmap; offCmap];
colormap(combinedCmap);

cc = colorbar;
%c.Label.String = 'Shading intensity (diagonal blue / off-diagonal red)';
cc.Ticks = linspace(0,1,5);
hold off;

%% RMSE
rmse = sqrt(mean((alpha_predicted - alpha_actual).^2))
nrmse = rmse / (max(alpha_actual) - min(alpha_actual))