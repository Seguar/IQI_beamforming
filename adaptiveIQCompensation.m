function [y, w_opt, w_opt_vec] = adaptiveIQCompensation(x, M, w)
% Blind adaptive IQ compensation on a single complex channel.
% M is the diagonal step-size matrix. Use w_opt to warm-start another pass.
% The first L-1 samples are zero while the L-tap delay line fills.
x = x(:);
w_opt = w(:);
L = numel(w_opt);
y = zeros(size(x));
if nargout > 2
    w_opt_vec = zeros(L, numel(x));
end

for n = L:numel(x)
    idx = n:-1:n-L+1;
    y(n) = x(n) + w_opt.' * conj(x(idx));
    w_opt = w_opt - M * y(idx) * y(n);
    if nargout > 2
        w_opt_vec(:,n) = w_opt;
    end
end
end
