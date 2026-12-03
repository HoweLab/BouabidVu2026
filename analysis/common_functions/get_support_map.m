% input
% support_4d:       m x n x p x mouse = support volume for each mouse, 
%                     where m x n x p is the size of the map volume, and 
%                     mouse is the 4th d
% support_thresh:   the minimal support required by mouse; smaller values
%                     will be set to nan
% min_mice:         the minimal number of mice required to establish
%                     support; less than this will be set to nan
%
% Mai-Anh Vu, 2026/10/26

function support_map = get_support_map(support_4d,support_thresh,min_mice)

% first magnitude threshold
above_thresh = support_4d >= support_thresh; 
support_4d(~above_thresh) = nan;

% now mean
support_map = nanmean(support_4d,4);
% support_map = nanmax(support_4d,[],4);

% then mouse n threshold
enough_mice = sum(~isnan(support_4d), 4) >= min_mice;
support_map(~enough_mice) = nan;




