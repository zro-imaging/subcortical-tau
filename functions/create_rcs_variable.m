function X = create_rcs_variable(x,knots)
% CREATE_RCS_VARIABLE  Restricted cubic spline basis for a continuous variable.
%
%   X = create_rcs_variable(x, knots)
%
% Returns the restricted cubic spline (natural spline) basis of x for the
% given knots, following Harrell, Regression Modeling Strategies. The first
% column is x itself and the remaining k-2 columns are the truncated-cubic
% terms, so k knots give k-1 columns. Add the columns of X to the model as
% separate predictors. Uses pf() for the positive part.
%

% x: Variable in column format
% knots: Can be given in any order

knots = sort(knots);

k = length(knots);


X(:,1) = x;

for j = 1:k-2

    X(:,j+1) = pf(x-knots(j)).^3-pf(x-knots(k-1)).^3*(knots(k)-knots(j))/(knots(k)-knots(k-1))+pf(x-knots(k)).^3*(knots(k-1)-knots(j))/(knots(k)-knots(k-1));
    X(:,j+1) = X(:,j+1)/(knots(k)-knots(1))^2;

end


