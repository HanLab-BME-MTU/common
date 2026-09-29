function [sucess,pTable]=boxPlotCellArray(cellArrayData,nameList,convertFactor,notchOn,plotIndivPoint,varargin)
% pTable: table of all pairwise comparisons actually computed, with columns
%   Group1, Group2 (indices into nameList), p (raw p-value), stars (significance string).
%   Populated regardless of whether the comparison was drawn on the plot, so the
%   real p-values are always available even when only stars are shown visually.
%   Significance thresholds (fixed lab convention for this figure set):
%     *    p < 0.05
%     **   p < 1e-3
%     ***  p < 1e-5
%     **** p < 1e-8
%     n.s. otherwise
% function []=boxPlotCellArray(cellArrayData,nameList,convertFactor,notchOn,plotIndivPoint,forceShowP) automatically converts cell array
% format input to matrix input to use matlab function 'boxplot'
% input: cellArrayData          cell array data
%           nameList            cell array containing name of each
%                               condition (ex: {'condition1' 'condition2' 'condition3'})
%           convertFactor       conversion factor for physical unit (ex.
%                               pixelSize, timeInterval etc...)
%           forceShowP          0 if you want to show only significant p
%                               1 if you want to show all p
%                               2 if you do not want to show any p
%           outlierMethod       'hard', iqr (default) or mad
% Example:
% sampleArray{1}=randn(100,1);
% sampleArray{2}=randn(100,1)*1.3+2;
% sampleArray{3}=randn(50,1)*1.5+1;
% nameList={'G1','G2','G3'};
% boxPlotCellArray(sampleArray,nameList,1,1,1)
% --- OPTIONAL OUTLIER FILTERING (added) ---
% usage:
% boxPlotCellArray(dataCell, labels, ..., 'outlierMethod','hard', 'hardMax',500)
% boxPlotCellArray(..., 'outlierMethod','iqr', 'iqrK',3)
% boxPlotCellArray(..., 'outlierMethod','mad', 'madK',5)
% Sangyoon Han, March 2016
%
% Cleaned up August 2026: the calling scripts in this project build the
% "one cell per condition" group array in inconsistent orientations
% (1 x numConditions in some places, numConditions x 1 in others,
% depending on whether an extra transpose was applied before cellfun).
% Rather than chase every call site, this function now normalizes its
% own inputs on entry, so it behaves the same no matter which
% orientation the caller passes in. See the "Orientation normalization"
% block right below.
sucess=false;

% --- Orientation normalization (fixes recurring 1xN vs Nx1 shape bugs) ---
% This project calls boxPlotCellArray with the "list of groups" cell
% array built in both row (1xN) and column (Nx1) orientations, depending
% on which line built it (e.g. cellfun(...,FAstructGroup,...) vs
% cellfun(...,FAstructGroup',...)). Instead of relying on every caller to
% pass the "right" shape (and to also flip nameList to match, which is
% itself an easy thing to get wrong or forget), normalize once here:
% always work with a column cell of groups, and make sure each group's
% data is itself a column vector before anything downstream touches it.
cellArrayData = cellArrayData(:);
cellArrayData = cellfun(@(x) x(:), cellArrayData, 'UniformOutput', false);
if nargin>=2 && ~isempty(nameList)
    nameList = nameList(:);
end

[lengthLongest]=max(cellfun(@(x) length(x),cellArrayData));
%If there is no data, exclude them in the plot
idEmptyData = cellfun(@isempty,cellArrayData);
cellArrayData(idEmptyData)=[];
sucess=false;
pTable = table('Size',[0 4],'VariableTypes',{'double','double','double','string'}, ...
    'VariableNames',{'Group1','Group2','p','stars'});

% Return when one of columns are all NaNs
isAnyGroupAllNaNs = cellfun(@(x) all(isnan(x)), cellArrayData);
if any(isAnyGroupAllNaNs)
    % Making the 1xN vector if isAnyGroupAllNaNs is Nx1 vector
    if size(isAnyGroupAllNaNs,1)>1
        isAnyGroupAllNaNs=isAnyGroupAllNaNs';
    end
    disp([num2str(find(isAnyGroupAllNaNs)) 'th group contains all NaNs. Returning...'])
    return
end
numConditions = numel(cellArrayData);
matrixData = NaN(lengthLongest,numConditions);
for k=1:numConditions
    matrixData(1:length(cellArrayData{k}),k) = cellArrayData{k};
end
if all(isnan(matrixData(:)))
    disp('All data are NaNs. Returning...')
    return
end
ip = inputParser;
ip.CaseSensitive = false;
addRequired(ip,'cellArrayData');
addOptional(ip,'nameList',arrayfun(@(x) num2str(x),(1:numConditions),'UniformOutput',false));
addOptional(ip,'convertFactor',1);
addOptional(ip,'notchOn',true);
addOptional(ip,'plotIndivPoint',true);
addParameter(ip,'forceShowP',false);
addParameter(ip,'markerSize',1.5);
addParameter(ip,'ax',gca);
addParameter(ip,'horizontalPlot',false);
addParameter(ip,'forceTtest',false);
addParameter(ip,'singleColor',0);
addParameter(ip,'outlierMethod','iqr');
addParameter(ip,'iqrK', 3)
addParameter(ip,'jitterMode','kde');      % 'hist' (original) or 'kde'
addParameter(ip,'jitterLog',true);        % if true, it will use log to condense the width
addParameter(ip,'jitterGamma',0.7);       % 0.5~1.0 recommended
addParameter(ip,'kdePoints',512);         % KDE grid resolution
addParameter(ip,'kdeBandwidth',[]);       % If [], automatic. if number, it will be the width
parse(ip,cellArrayData,nameList,convertFactor,notchOn,plotIndivPoint,varargin{:});
ax=ip.Results.ax;
horizontalPlot=ip.Results.horizontalPlot;
markerSize = ip.Results.markerSize;
forceShowP = ip.Results.forceShowP;
notchOn = ip.Results.notchOn;
plotIndivPoint = ip.Results.plotIndivPoint;
convertFactor = ip.Results.convertFactor;
forceTtest =  ip.Results.forceTtest;
singleColor = ip.Results.singleColor;
outlierMethod = ip.Results.outlierMethod;
jitterMode   = lower(string(ip.Results.jitterMode));
jitterLog    = ip.Results.jitterLog;
jitterGamma  = ip.Results.jitterGamma;
kdePoints    = ip.Results.kdePoints;
kdeBandwidth = ip.Results.kdeBandwidth;
iqrK = ip.Results.iqrK;
nameList(idEmptyData)=[];
boxWidth=0.5;
scatterWidth=boxWidth*2;
whiskerRatio=0.5;
matrixData=matrixData*convertFactor;
% try
%     nameListNew = cellfun(@(x,y) [x],nameList,cellArrayData,'UniformOutput', false);
% catch
%     nameList=arrayfun(@num2str,(1:numel(cellArrayData))','unif',false);
%     nameListNew = cellfun(@(x,y) [x '(N=' num2str(sum(~isnan(y))) ')'],nameList,cellArrayData,'UniformOutput', false);
% end
nameListNew = nameList;
% Generating color group
%      r  red       1
%      g  green     2
%      b  blue      3
%      y  yellow    4
%      m  magenta   5
%      c  cyan      6
%      a  apple green 7
%      d  dark gray 8
%      e  evergreen 9
%      f  fuchsia   10
%      h  honey     11
%      i  indigo    12
%      j  jade      13
%      l  lilac     14
%      n  nutbrown  15
%      p  pink      16
%      q  kumquat   17
%      s  sky blue  18
%      t  tan       19
%      u  umber     20
%      v  violet    21
%      z  zinc      22
%      k  black     23
colorSwitch = 'qkjlrabnfilkpuvdt';
color = extendedColors(colorSwitch);
onlyOneDataAllGroups=false;
numCategories = numel(cellArrayData);
while size(color,1)<numCategories
    color = [color; color];
end
hold off
% --- OPTIONAL OUTLIER FILTERING (added) ---
% usage:
% boxPlotCellArray(dataCell, labels, ..., 'outlierMethod','hard', 'hardMax',500)
% boxPlotCellArray(..., 'outlierMethod','iqr', 'iqrK',3)
% boxPlotCellArray(..., 'outlierMethod','mad', 'madK',5)
% outlierMethod = '';
hardMax = inf;
hardMin = -inf;
% iqrK = 3;      % Tukey rule (3 is conservative)
madK = 5;      % median +/- madK*MAD (robust)
% apply filtering per group
for gi = 1:numel(cellArrayData)
    x = cellArrayData{gi};
    x = x(isfinite(x)); % always remove NaN/Inf
    switch outlierMethod
        case "hard"
            x = x(x >= hardMin & x <= hardMax);
        case "iqr"
            if ~isempty(x)
                q1 = prctile(x,25);
                q3 = prctile(x,75);
                I  = q3-q1;
                lo = q1 - iqrK*I;
                hi = q3 + iqrK*I;
                x = x(x >= lo & x <= hi);
            end
        case "mad"
            if ~isempty(x)
                med = median(x);
                m = mad(x,1); % median absolute deviation
                lo = med - madK*m;
                hi = med + madK*m;
                x = x(x >= lo & x <= hi);
            end
    end
    cellArrayData{gi} = x;
end
% --- END OPTIONAL OUTLIER FILTERING ---
% Remaking matrixData
[lengthLongest]=max(cellfun(@(x) length(x),cellArrayData));
numConditions = numel(cellArrayData);
matrixData = NaN(lengthLongest,numConditions);
for k=1:numConditions
    matrixData(1:length(cellArrayData{k}),k) = cellArrayData{k};
end
if all(isnan(matrixData(:)))
    disp('All data are NaNs. Returning...')
    return
end
% --- Force every group data to be a column vector (FIX for row vectors) ---
cellArrayData = cellfun(@(x) x(:), cellArrayData, 'UniformOutput', false);
onlyOneDataPerEachGroup=false(1,numCategories);
if plotIndivPoint
    % individual data jitter plot
%     numCategories = size(matrixData,2);
    % width=boxWidth/2;
    uArrayAll = cell(size(cellArrayData));
    Nall = cell(size(cellArrayData));
    for ii=1:numCategories
        % Nall{ii} = histcounts(cellArrayData{ii,1});
        xi = cellArrayData{ii,1};
        xi = xi(:); % for safety
        uArrayAll{ii} = unique(xi(~isnan(xi)));
        Nall{ii} = histcounts(xi(~isnan(xi)));
        % uArrayAll{ii} = unique(cellArrayData{ii,1}(~isnan(cellArrayData{ii,1}),:));
    end
%     if mean(cellfun(@(x,y) length(y)/length(x),uArrayAll,cellArrayData))>3
%         Nmax = max(cellfun(@max,cellfun(@(x,y) arrayfun(@(z) sum(y==z),x) ,uArrayAll,cellArrayData,'unif',false)));
%     else
        Nmax = max(cellfun(@max,Nall));
%     end
    for ii=1:numCategories
        curNumData = numel(cellArrayData{ii,1});
        if curNumData==1
            plot(ii,cellArrayData{ii,1},'k.')
            onlyOneDataPerEachGroup(ii)=true;
        else
            % xData = ii+0.1*boxWidth*(randn(max(cellfun(@length,cellArrayData)),1));
            % % Need to take care of xData more wisely
            % % Going with matrixData(:,ii)
            % uCurArray = unique(cellArrayData{ii,1}(~isnan(cellArrayData{ii,1}),:));
            % if 3*length(uCurArray) < sum(~isnan(cellArrayData{ii,1}))
            %     N = arrayfun(@(x) sum(cellArrayData{ii,1}==x),uCurArray)';
            %     edges=[uCurArray' nanmax(cellArrayData{ii,1})];
            %     curMaxNratio = max(N/Nmax);
            %     scatterWidth = boxWidth/curMaxNratio;
            % else
            %     [N,edges] = histcounts(cellArrayData{ii,1});
            % end
            % for jj=1:numel(N)
            %
            %     % Get the subpopulation
            %     curIdx = cellArrayData{ii,1}>=edges(jj) & cellArrayData{ii,1}<edges(jj+1);
            %     % Calculate the width according to N(jj)
            %     xData(curIdx) = ii - N(jj)/Nmax*scatterWidth/2 + N(jj)/Nmax*scatterWidth*(rand(size(xData(curIdx),1),1));
            % end
            % if singleColor==0
            %     curColor = color(ii,:);
            % else
            %     curColor = singleColor;
            % end
            % if horizontalPlot
            %     scatter(ax, cellArrayData{ii,1}, xData,'filled','MarkerFaceColor',curColor*0.5,'MarkerEdgeColor','none','SizeData',markerSize)
            % else
            %     scatter(ax, xData,matrixData(:,ii),'filled','MarkerFaceColor',curColor*0.5,'MarkerEdgeColor','none','SizeData',markerSize)
            % end
            y = matrixData(:,ii);
            y = y(~isnan(y));

            % base random jitter (centered at group index)
            xData = ii + (rand(size(y)) - 0.5) * 1e-6; % tiny init

            switch jitterMode
                case "hist"
                    % ===== ?? ?? ?? =====
                    [N,edges] = histcounts(y);
                    NmaxBin = max(N);
                    for jj=1:numel(N)
                        curIdx = (y>=edges(jj) & y<edges(jj+1));
                        frac = N(jj)/max(NmaxBin,1);

                        % log/sqrt ?? ?? (???)
                        if jitterLog
                            frac = log1p(9*frac)/log(10);   % 0~1? ??
                        else
                            frac = frac.^jitterGamma;
                        end

                        w = scatterWidth * frac;
                        xData(curIdx) = ii + (rand(sum(curIdx),1)-0.5).*w;
                    end

                case "kde"
                    % ===== KDE ?? (violin-like) =====
                    yMin = min(y); yMax = max(y);
                    if yMin==yMax
                        dens = ones(size(y));
                    else
                        yi = linspace(yMin, yMax, kdePoints);

                        if isempty(kdeBandwidth)
                            f = ksdensity(y, yi);  % auto bandwidth
                        else
                            f = ksdensity(y, yi, 'Bandwidth', kdeBandwidth);
                        end

                        dens = interp1(yi, f, y, 'linear', 'extrap'); % ? ?? local density
                        dens = dens / max(dens + eps);                % 0~1 normalize
                    end

                    % ? ??: log ?? power? ??? ????? ?? ??
                    if jitterLog
                        dens = log1p(9*dens)/log(10);      % 0~1 (??? ??)
                    else
                        dens = dens.^jitterGamma;
                    end

                    w = scatterWidth .* dens;
                    xData = ii + (rand(size(y))-0.5) .* w;
            end

            % ---- scatter plot ----
            if singleColor==0
                curColor = color(ii,:);
            else
                curColor = singleColor;
            end
            lighten = 0.75; % 0~1, The higher, the lighter (0.7~0.9 recommended)
            ptColor = curColor + (1-curColor)*lighten;   % mix with white color

            if horizontalPlot
                h=scatter(ax, y, xData,'filled','MarkerFaceColor',ptColor,...
                    'MarkerEdgeColor','none','SizeData',markerSize);
            else
                h=scatter(ax, xData, y,'filled','MarkerFaceColor',ptColor,...
                    'MarkerEdgeColor','none','SizeData',markerSize);
            end
            try
                h.MarkerFaceAlpha = 0.15;
                h.MarkerEdgeAlpha = 0.0;
            catch
            end
        end
        hold on
    end
    alpha(.5)
end
if all(onlyOneDataPerEachGroup)
    onlyOneDataAllGroups=true;
end
% color setting for box plots
if singleColor==0
    colors = color; %(ii,:);
else
    colors = color(2,:); %singleColor;
end
if ~onlyOneDataAllGroups %Here I need to change color option for single color.
    if notchOn %min(sum(~isnan(matrixData),1))>20 ||
        if horizontalPlot
            boxplot(ax,matrixData,'whisker',whiskerRatio,'notch','on',...
                'labels',nameListNew,'symbol','','widths',boxWidth,'jitter',0,'colors',colors,'Orientation','horizontal');%, 'labelorientation','inline');
        else
            boxplot(ax,matrixData,'whisker',whiskerRatio,'notch','on',...
                'labels',nameListNew,'symbol','','widths',boxWidth,'jitter',0,'colors',colors);%, 'labelorientation','inline');
        end
    else % if the data is too small, don't use notch
%         boxplot(matrixData,'whisker',whiskerRatio*0.95,'notch','off',...
%             'labels',nameListNew,'symbol','','widths',boxWidth,'jitter',0,'colors','k');%, 'labelorientation','inline');
        if horizontalPlot
            boxplot(ax,matrixData,'whisker',whiskerRatio,...
                'labels',nameListNew,'symbol','','widths',boxWidth,'jitter',1,'colors',colors,'Orientation','horizontal');%, 'labelorientation','inline');
        else
            boxplot(ax,matrixData,'whisker',whiskerRatio,...
                'labels',nameListNew,'symbol','','widths',boxWidth,'jitter',0,'colors',colors);%, 'labelorientation','inline');
        end
    end
else
    xlim([0 numCategories+1])
    set(ax,'XTick',1:numCategories)
    set(ax,'XTicklabel',nameListNew)
end
set(findobj(ax,'LineStyle','--'),'LineStyle','-')
set(findobj(ax,'tag','Median'),'LineWidth',2)
% set(gca,'XTick',1:numel(nameList))
% set(gca,'XTickLabel',nameList)
if ~horizontalPlot
    set(ax,'XTickLabelRotation',45)
end
% We assume that at each cell array, there is Nx1 vectors (not 1xN vectors)
% we flip them if they are in row vectors:
if size(cellArrayData{1},1)==1 && size(cellArrayData{1},2)>1
    cellArrayData = cellfun(@transpose, cellArrayData, 'unif', false);
elseif numel(cellArrayData)>1 && size(cellArrayData{2},1)==1 && size(cellArrayData{2},2)>1
    cellArrayData = cellfun(@transpose, cellArrayData, 'unif', false);
end
% We also have to format cellArrayData to be only a colume.
if size(cellArrayData,1)==1 && size(cellArrayData,2)>1
    cellArrayData = cellArrayData';
end
% hold on
% perform ranksum test for every single combination
maxPoint = quantile(matrixData,[0.25 0.75]);
if size(matrixData,2)>1 && size(matrixData,1)>1
    maxPoint2 = maxPoint(2,:)+(maxPoint(2,:)-maxPoint(1,:))*whiskerRatio;
    maxPoint2 = max(maxPoint2);
else
    maxPoint2 = maxPoint(2)+(maxPoint(2)-maxPoint(1))*whiskerRatio;
end
lineGap=maxPoint2*0.05;
xGap = 0.05;
% q=-2*lineGap;
method='';
qUsed=[];
if numel(cellArrayData)>2 && min(cellfun(@numel,cellArrayData))>2
    method = 'ANOVA with Tukey?s honestly significant difference procedure';
    [pAnova,~,stat] = anova1(matrixData,nameList,"off");
    if pAnova<0.05
        c = multcompare(stat,"Display","off");
    else
        c = [];
    end
else
    c=[];
end
for k=1:(numConditions-1)
%     q=-2*lineGap + 0.5*lineGap*(k-1); %0.5*lineGap*mod(k-1,2);
    for ii=k+1:numConditions
        if numel(cellArrayData{k})>1 && numel(cellArrayData{ii})>1
            if isempty(c)
                if kstest(cellArrayData{k}) && ~forceTtest % this means the test rejects the null hypothesis
                    method = 'ranksum test';
                    [p]=ranksum(cellArrayData{k},cellArrayData{ii});
                else
                    method = 'unpaired t-test';
                    [~,p]=ttest2(cellArrayData{k},cellArrayData{ii});
                end
            else
                % find the correnponding condition
                p = c(c(:,1)==k & c(:,2)==ii,6);
            end

            % Record every computed p-value regardless of whether it is drawn,
            % so the caller can always retrieve the real number (e.g., to embed
            % in an export filename or metadata) even though only stars are shown.
            starsStr = pValueToStars(p);
            pTable = [pTable; {k, ii, p, starsStr}]; %#ok<AGROW>
            if (p<0.05 && forceShowP~=2) || forceShowP==1 
%                 q = quantile(cell2mat(cellArrayData(k:ii)),0.92);
                q = max(cellfun(@(x) quantile(x,0.95),cellArrayData(k:ii)));
                tol=0.95*lineGap;
                a=find(abs(qUsed-q(1))<tol,1);
                while ~isempty(a) %ismember(q,qUsed)
                    q=qUsed(a)+lineGap;
                    a=find(abs(qUsed-q)<tol,1);
                end
                qUsed = [qUsed q];
                q=q+lineGap;
                if horizontalPlot
                    line(ax,ones(1,2)*(maxPoint2+q),[k ii], 'Color','k')
                else
                    line(ax,[k+xGap ii-xGap], ones(1,2)*(q),'Color','k')
                end
                q=q+lineGap*0.5;
                if horizontalPlot
                    t=text(ax,maxPoint2+q, floor((k+ii)/2)+0.3, starsStr);
                    t.Rotation=45;
                else
                text(ax,(k+ii)/2, q, starsStr, 'HorizontalAlignment','center');
                end
            end
        end
    end
end
% q=q+lineGap*3;
% minPoint = quantile(matrixData,[0.25 0.75]);
% if size(matrixData,2)>1 && size(minPoint,1)>1
%     minPoint2 = minPoint(1,:)-(minPoint(2,:)-minPoint(1,:))*whiskerRatio;
%     minPoint2 = min(minPoint2);
% else
%     minPoint2 = minPoint(2)-(minPoint(2)-minPoint(1))*whiskerRatio;
% end
% if plotIndivPoint && ~forceShowP
%     maxPoint2 = quantile(matrixData(:),0.99);
% else
%     maxPoint2 = maxPoint2+q;
% end
% if maxPoint2>minPoint2-lineGap*2
%     if horizontalPlot
%         xlim([minPoint2-lineGap*10 maxPoint2+lineGap*10])
%     else
%         try
%             ylim([minPoint2-lineGap*5 maxPoint2+lineGap*12])
%         catch
%             ylim auto
%         end
%     end
% else
%     if horizontalPlot
%         xlim auto
%     else
%         ylim auto
%     end
% end
xlim auto
ylim auto

% Reserve vertical room so that (a) the N= labels at the bottom and (b) the
% tallest significance bracket at the top never overlap the plotted data or
% get clipped at the axes edge.
curYLim = ylim;
yRange = curYLim(2) - curYLim(1);
bottomMargin = 0.14*yRange;
topNeeded = curYLim(2);
if ~isempty(qUsed)
    topNeeded = max(topNeeded, max(qUsed) + lineGap*1.5);
end
topMargin = 0.06*yRange; % small breathing room even when there is no bracket
newYLim = [curYLim(1)-bottomMargin, max(curYLim(2),topNeeded)+topMargin];
ylim(ax,newYLim);

% Sample number writing on the base (now sits in the reserved bottom margin).
% Tagged separately so its font size can be fixed at 5pt below, independent of
% the 7pt used for every other text element in this figure set.

for k=1:numConditions
    text(ax,k,newYLim(1)+0.4*bottomMargin,...
        ['N=' num2str(sum(~isnan(cellArrayData{k})))],...
        'HorizontalAlignment','center','Tag','NLabel');
end
% text(ax,ii-1.5,ax.YLim(1)+lineGap,method)
title(method)
set(ax,'FontSize',7)
set(findobj(ax,'Type','Text'),'FontSize',7) % unified to 7pt across the whole figure set (was 6)
set(findobj(ax,'Tag','NLabel'),'FontSize',5) % N= labels specifically use 5pt
sucess=true;

hold off

end

function starsStr = pValueToStars(p)
% Fixed significance convention for this figure set:
%   *    p < 0.05
%   **   p < 1e-3
%   ***  p < 1e-5
%   **** p < 1e-8
%   n.s. otherwise
if isempty(p) || isnan(p)
    starsStr = 'n.s.';
elseif p < 1e-8
    starsStr = '****';
elseif p < 1e-5
    starsStr = '***';
elseif p < 1e-3
    starsStr = '**';
elseif p < 0.05
    starsStr = '*';
else
    starsStr = 'n.s.';
end
end

