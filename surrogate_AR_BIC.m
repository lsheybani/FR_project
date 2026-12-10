function [surr, p_opt, ar_coeff] = surrogate_AR_BIC(x, nsurr, order_max)
% SURROGATE_AR_BIC
% AR sieve bootstrap surrogate with BIC-based AR order selection
%
% Inputs:
%   x         : 1D time series (vector)
%   nsurr     : number of surrogates to generate
%   order_max : maximum AR order to test
%
% Outputs:
%   surr      : matrix [nsurr x N] of surrogate time series
%   p_opt     : selected AR order (BIC)
%   ar_coeff  : AR coefficients of fitted model

% Ensure row vector
x = x(:)';
N = length(x);

% ----------------------------
% 1. BIC-based AR order selection
% ----------------------------
BIC = zeros(1, order_max);

for p = 1:order_max
    [~, err_var] = aryule(x, p);          % Yule-Walker AR fit
    BIC(p) = N*log(err_var) + p*log(N);   % BIC formula instead of AIC because BIC penalizes too much complexity (AIC increases with order_max)
end

[~, p_opt] = min(BIC);                   % select order with minimal BIC

% ----------------------------
% 2. Fit final AR model
% ----------------------------
[a_full, ~] = aryule(x, p_opt);          
ar_coeff = -a_full(2:end);               % AR coefficients

% ----------------------------
% 3. Compute residuals
% ----------------------------
resid = zeros(1, N);
for t = p_opt+1:N
    resid(t) = x(t) - ar_coeff * x(t-1:-1:t-p_opt)';
end

% Remove NaNs (should not happen, but for safety)
med = median(resid(p_opt+1:end));
resid(isnan(resid)) = med;

% Center residuals (mean zero)
resid = resid - mean(resid);

% ----------------------------
% 4. Generate surrogates
% ----------------------------
surr = zeros(nsurr, N);

for i = 1:nsurr
    % Resample residuals with replacement
    boot_resid = resid(randi(length(resid), 1, N));
    
    % Reconstruct surrogate using AR recursion
    xs = zeros(1, N);
    xs(1:p_opt) = x(1:p_opt);  % seed with original initial values
    for t = p_opt+1:N
        xs(t) = ar_coeff * xs(t-1:-1:t-p_opt)' + boot_resid(t);
    end
    surr(i,:) = xs;
end

end
