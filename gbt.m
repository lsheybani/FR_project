

clear all

work_on_shuffle = 0;

file = '\your_path\model_Delphos.mat';     % input the 3-D matrix with FR incidence across all solution points
nBoot = 500;        % set to 1 if you only want to plot the actual values and the predicted values

load(file)
x_original = HFOrate;

shuffle_R2_gbt = nan(nBoot, 1);

if ~work_on_shuffle
    nBoot = 1;
end

% NOTE: in initial analyses, we noticed that the residuals had a positive
% linear relationship with actual values, explaining why we used more
% complex models, including a log-transformation of the values.

for nLoop = 1 : nBoot    % the first loop is with the actual data

    disp(['Loop ' num2str(nLoop) '/' num2str(nBoot)])

    if work_on_shuffle
        [m_dim, n_dim, k_dim] = size(x_original);
        x_flat = x_original(:);
        x_shuffled = x_flat(randperm(numel(x_flat)));
        x = reshape(x_shuffled, m_dim, n_dim, k_dim);
    else
        x = x_original;
    end

    % Assuming the matrix 'x' is of size m x n x k
    % 'x' holds the dependent variable values (target/output)
    % 'm', 'n', 'k' represent the three predictors.

    [m_dim, n_dim, k_dim] = size(x);

    inputs = [];
    outputs = [];
    for m = 1:m_dim
        for n = 1:n_dim
            for k = 1:k_dim
                % Store predictors (m, n, k) and the corresponding value of x
                inputs = [inputs; m, n, k];
                outputs = [outputs; x(m, n, k)];
            end
        end
    end

    template = templateTree('MaxNumSplits', 10);
    gbtModel = fitrensemble(inputs, outputs, 'Method', 'LSBoost', ...
        'NumLearningCycles', 100, 'Learners', template);
    y_pred_gbt = predict(gbtModel, inputs);
    res_gbt = outputs - y_pred_gbt;
    R2_gbt = 1 - sum(res_gbt.^2) / sum((outputs - mean(outputs)).^2);

    if ~work_on_shuffle
        disp(['Gradient Boosted Trees R^2: ', num2str(R2_gbt)]);
    end

    if ~work_on_shuffle
        true_R2_gbt = R2_gbt;
    else
        shuffle_R2_gbt(nLoop,1) = R2_gbt;
    end

end

p_gbt = (length(find(shuffle_R2_gbt > true_R2_gbt)) + 1) / (nBoot);

save('\your_path\ModelFit.mat', 'shuffle_R2_gbt', 'nBoot')
