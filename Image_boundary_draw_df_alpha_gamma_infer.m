% Load image
img = imread('ISIC_0009883.jpg');

% Convert to HSV
I_hsv = rgb2hsv(img);
H = I_hsv(:,:,1); % hue
S = I_hsv(:,:,2); % saturation (high saturation means neglecting faint portions)
V = I_hsv(:,:,3); % value is brightness (keeps pixels that are darker than bright white (to exclude highlights/background).)
            
% Threshold based on saturation and value
mask = (S >0.38) & (V <0.9);  %increase V if lesion is lighter
% ---- Keep largest component --
cc = bwconncomp(mask);
if cc.NumObjects > 0
    numPixels = cellfun(@numel, cc.PixelIdxList);
    [~, idx] = max(numPixels);
    lesion = false(size(mask));
    lesion(cc.PixelIdxList{idx}) = true;
else
    lesion = mask;
end

% Extract boundary as binary mask
boundary = bwperim(lesion);
[height, width] = size(lesion);

% Make sure boundary is logical
boundary = logical(boundary);
% --- Increase boundary width ---
se = strel('disk', 1);   
boundary_thick = imdilate(boundary, se);
% Create a gray background image
bg = uint8(200 * ones(size(boundary)));
% Overlay black boundary
grayWithBlackBoundary = bg;
grayWithBlackBoundary(boundary_thick) = 0;
imshow(grayWithBlackBoundary);

figure(2);
imshow(img); hold on;
visboundaries(lesion, 'Color','k','LineWidth',2);

BW = boundary;
minSize = min(height, width);

% --- 12 log-spaced box sizes ---
sizes = unique(round(logspace(log10(2), log10(minSize/3), 12))); %selecting boxsizes from 2 to minSize/3
N = zeros(size(sizes));

    % --- Box-counting ---
    for k = 1:length(sizes)
        s = sizes(k);
        r = ceil(height / s);
        c = ceil(width / s);
        BW2 = false(r, c);

        for i = 1:r
            for j = 1:c
                block = BW((i-1)*s+1 : min(i*s,height), ...
                           (j-1)*s+1 : min(j*s,width));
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
    figure(3);
    plot(logS(best_idx), logN(best_idx),'o-')
    D = -p_final(1);

% alpha prediction
           a1 = 1.0229;
           b1 = 0.1482;
  
           alpha_predicted = (1/b1) * log((D) / a1);

%error calculation for alpha
% simulation_ df_dferror
data = [ ...
    1.0499 0.0191;  1.0565 0.0188;  1.0648 0.0195;  1.0741 0.0202
    1.0841 0.0206;  1.0962 0.0212;  1.1086 0.0217;  1.1230 0.0220
    1.1397 0.0235;  1.1556 0.0236;  1.1735 0.0239;  1.1938 0.0251
    1.2138 0.0257;  1.2333 0.0263;  1.2564 0.0258;  1.2783 0.0259
    1.3008 0.0251;  1.3474 0.0255;  1.3929 0.0239;  1.4351 0.0233
    1.5106 0.0228;  1.5462 0.0219;  1.5805 0.0223 ];
    D_table = data(:,1);
    sigmaD_table = data(:,2);
    sigmaD = interp1(D_table, sigmaD_table, D, 'pchip', 'extrap');
    alpha_error = sigmaD / (b1 * D );
% gamma prediction
            a2=-0.021;
            b2=0.481;
            gamma = a2*(alpha_predicted )+ b2;
            gamma_error = abs(a2) * alpha_error;

 
fprintf('Estimated fractal dimension: %.3f\n', D);
fprintf('Estimated alpha: %.3f\n', alpha_predicted);
fprintf('alpha error:  %.3f\n', alpha_error);
fprintf('Estimated gamma: %.3f\n', gamma);
fprintf('gamma error: %.3f\n', gamma_error);
