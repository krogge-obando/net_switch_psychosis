function z = nan_zscore(x,varargin)

if nargin == 2
    dim = varargin{1};
    z = (x-nanmean(x,dim))./nanstd(x,[],dim);
elseif nargin == 1
    z = (x-nanmean(x))./nanstd(x);
else
    error('More than two inputs');
end

end
