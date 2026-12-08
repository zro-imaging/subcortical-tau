function y = pf(x)
% PF  Positive part of a vector, elementwise.
%
%   y = pf(x)
%
% Returns a column vector in which the non-positive entries of x are set to
% zero and the positive entries are kept (NaN stays NaN). Helper used by
% create_rcs_variable to build the truncated-cubic spline terms.
%

for i = 1:length(x)

if x(i) <= 0 
    
    y(i) = 0; 
    
elseif x(i) > 0 
    
    y(i) = x(i);
    
else
    
    y(i) = NaN;
    
end

y = y';

end