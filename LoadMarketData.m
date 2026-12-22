%function LoadMarketData(month,day)

warning('off','all')
year  = 2023;
% Build the file name as a single char array
filename_vol = [month '_' day '.xlsx']; % Volatility surface data
sheet = 1; % Sheet index

% Read the entire sheet as a table
vol_table = readtable(filename_vol, 'Sheet', sheet, 'ReadVariableNames', true);
% Extract Mid volatilities (every second column starting from the second)
mid_col_indices = 2:2:width(vol_table); % Mid columns: 2, 4, 6, ..., 22
mid_vols_raw = vol_table{2:end, mid_col_indices}; % Skip header row
% Define desired column order (5D Put to 35D Call)
desired_col_order = [11, 9, 7, 5, 3, 1, 2, 4, 6, 8, 10]; % Ordered from 5D Put to 35D Call
% Reorder volatilities accordingly
vol0 = mid_vols_raw(:, desired_col_order)/100;
% Black-Scholes delta values (negative for puts, positive for calls)
delta = [-0.05, -0.1, -0.15, -0.25, -0.35, -0.5, 0.5, 0.35, 0.25, 0.15, 0.1, 0.05];
delta_put = [-0.05, -0.1, -0.15, -0.25, -0.35, -0.5, -0.65, -0.75, -0.85, -0.9, -0.95];
optflag = [{'Put'},  {'Put'},  {'Put'},  {'Put'},  {'Put'},  {'Put'}, ...
           {'Call'}, {'Call'}, {'Call'}, {'Call'}, {'Call'}, {'Call'}];

theta = sign(delta);

% Read spot exchange rate data
filename_spot = 'EURUSD_SpotExchangeRate_2023.xlsx'; % Spot rate file
sheet = 1;
% Read entire sheet as a numeric matrix
spot_data = readmatrix(filename_spot, 'Sheet', sheet);
date_serials = spot_data(:, 1);  % First column: Excel serial dates
spot_rates = spot_data(:, 2);    % Second column: Spot rates

% Convert serial dates to datetime format
dates = datetime(date_serials, 'ConvertFrom', 'excel');

date_str = [day '-' month '-' num2str(year)]; 
selected_date = datetime(date_str, 'InputFormat', 'dd-MMM-yyyy');
selected_date.Format = 'dd-MMM-yyyy';  

% Find the spot rate corresponding to the selected date
spot_index = find(dates == selected_date, 1);
if isempty(spot_index)
    error("Selected date (%s) not found in the dataset.", selected_date);
end
S0 = spot_rates(spot_index);

% Times to maturity / years
tau = [1/365; 1/52;  2/52;  3/52;  1/12;  2/12;  3/12;  4/12; 5/12; 6/12;  9/12;  1; ...
      1.5;     2;     3;     4;     5;  6;   7;    10; 15 ; 20; 25; 30];

if ~exist('output', 'dir')
    mkdir('output');
end

%https://eval.clarusft.com/api/rest/v1/Tickers?currency=EUR
%Yeld curve Yb EUR_OIS_ESTR_2023 - EUR OIS (EUROSTR)
%selected_date = datetime('01-Dec-2023', 'InputFormat', 'dd-MMM-yyyy');
%selected_date = datetime('27-Oct-2023', 'InputFormat', 'dd-MMM-yyyy');

filename_Yb = 'EUR_OIS_ESTR_implied.xlsx';

Yb_table = readtable(filename_Yb, 'Sheet', 1, 'ReadVariableNames', true);
Yb_table(1:2, :) = [];
ticker_tenorsYb = [1/52, 2/52, 3/52, 1/12, 2/12, 3/12, 4/12, 5/12, 6/12, 9/12, ...
                 1, 1.5, 2, 3, 4, 5, 6, 7, 10, 15, 20, 25, 30];
tauYb = [ 1/52;  2/52;  3/52;  1/12;  2/12;  3/12;  4/12; 5/12; 6/12;  9/12;  1; ...
      1.5;     2;     3;     4;     5;  6;   7;    10; 15 ; 20; 25; 30];
current_namesYb = Yb_table.Properties.VariableNames(2:end); % Excludes 'Dates'
new_namesYb = arrayfun(@(x) sprintf('Tau_%g', x), ticker_tenorsYb, 'UniformOutput', false);
new_variable_namesYb = [{'Dates'}, new_namesYb];
Yb_table.Properties.VariableNames = new_variable_namesYb;
date_serialsYb = Yb_table.Dates;
spot_indexYb = find(date_serialsYb == selected_date, 1);
if isempty(spot_indexYb)
    error('Selected date (%s) not found in the dataset.', selected_date);
end

[~, indicesYb] = ismember(tauYb, ticker_tenorsYb);
Yb = (table2array(Yb_table(spot_indexYb, indicesYb + 1)))/100 ;
if plot_load == 1
    % Plot the market yield curve of the base currency
    figure('Color', 'w');
    plot(tauYb,Yb,'r-o')
    xlabel('\tau/y', 'FontWeight', 'bold')
    ylabel('Y_€', 'FontWeight', 'bold')
    set(gca, 'FontSize', 12);
    title("EUR OIS (EUROSTR) yield curve " + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    print('-dpng','output/EUR yield curve data.png')
end

%Yeld curve Yt 	US_OIS_2023 - USD SWAP OIS
filename_Yt = 'US_OIS_2023.xlsx';
Yt_table = readtable(filename_Yt, 'Sheet', 1, 'ReadVariableNames', true);
Yt_table(1:2, :) = [];
ticker_tenorsYt = [ ...
    1/52, 2/52, 3/52, ...
    1/12, 2/12, 3/12, 4/12, 5/12, 6/12,7/12,8/12, 9/12, 10/12, 11/12 ...
    1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, ...
     15, 20, 25, 30 ...
];

tauYt = [ 1/52;  2/52;  3/52;  1/12;  2/12;  3/12;  4/12; 5/12; 6/12;  9/12;  1; ...
      1.5;     2;     3;     4;     5;  6;   7;    10; 15 ; 20; 25; 30];
current_namesYt = Yt_table.Properties.VariableNames(2:end); % Excludes 'Dates'
new_namesYt = arrayfun(@(x) sprintf('Tau_%g', x), ticker_tenorsYt, 'UniformOutput', false);
new_variable_namesYt = [{'Dates'}, new_namesYt];
Yt_table.Properties.VariableNames = new_variable_namesYt;
date_serialsYt = Yt_table.Dates;
spot_indexYt = find(date_serialsYt == selected_date, 1);
if isempty(spot_indexYt)
    error('Selected date (%s) not found in the dataset.', selected_date);
end
[~, indicesYt] = ismember(tauYt, ticker_tenorsYt);
Yt = (table2array(Yt_table(spot_indexYt, indicesYt + 1)))/100 ;

if plot_load == 1
    % Plot the market yield curve of the base currency
    figure('Color', 'w');
    plot(tauYt,Yt,'b-o')
    xlabel('\tau/y', 'FontWeight', 'bold')
    ylabel('Y_$', 'FontWeight', 'bold')
    set(gca, 'FontSize', 12);
    title("USD SWAP OIS yield curve " + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    print('-dpng','output/USD yield curve data.png')
end
Yb=Yb';
Yt=Yt';

% Convert from simple compounding to continuous compounding
Ybc = log(1+Yb.*tauYb)./tauYb;
Ytc = log(1+Yt.*tauYt)./tauYt;

% Plot to show the difference between simply and continuously compounded yields
if plot_load == 1
    figure('Color', 'w');
    plot(tauYb,Yb,'r--',tauYb,Ybc,'r',tauYt,Yt,'g--',tauYt,Ytc,'g')
    xlabel('\tau/y', 'FontWeight', 'bold')
    ylabel('Y', 'FontWeight', 'bold')
    legend('EUR OIS ESTR simply c.','EUR OIS ESTR continuously c.', ...
        'USD OIS SOFR simply c.','USD OIS SOFR continuously c.')
    set(gca, 'FontSize', 12);
    title('EUR and USD yield curves', 'FontSize', 14, 'FontWeight', 'bold');
    print('-dpng','output/simple continuous compounding.png')
end
% Substitute simply with continuosly compounded yields
Yb = Ybc;
Yt = Ytc;
vars = who;  
