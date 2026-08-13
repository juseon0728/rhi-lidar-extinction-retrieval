function [ALPHA_REFERENCE] = find_reference_alpha(LIDAR, REFERENCE_index, r_width, res)
% find_reference_alpha  Estimate the extinction coefficient at a reference
% distance from the log-range-corrected lidar signal.
%
% Within a window of +/- r_width around REFERENCE_index (converted to
% range bins via res), a linear regression of log(signal * range^2)
% against range is performed. The extinction coefficient is taken as
% half the magnitude of the regression slope (Collis and Russell, 2005).

index_width = fix(r_width / res);
index = 1;

for k = REFERENCE_index - index_width : REFERENCE_index + index_width
    X(index) = k * res;
    Y(index) = log(LIDAR(k) * X(index)^2);
    index = index + 1;
end

K(:,1) = X;
K(:,2) = 1;
Kernel = K' * K;

ALPHA_REFERENCE2 = inv(Kernel) * K' * Y';

ALPHA_REFERENCE = abs(ALPHA_REFERENCE2(1)) / 2;
