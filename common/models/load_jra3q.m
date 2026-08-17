function Model = load_jra3q(DayNumber)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%load JRA-3Q data for a particular day, and put into common analysis format
%
%IMPORTANT: uses regularly-gridded daily JRA-3Q files I have produced, not 
%the original model files
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%possible errors:
%0: success
%1. date not in valid range
%2. file not found

%settings
Settings.DataDir =  [LocalDataDir,'/JRA-3Q/regular/'];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%identify the files for this day, the one before and the one after
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

FileList = {};
for iDay=-1:1:1

  [y,m,d] = datevec(floor(DayNumber)+iDay);
  FileName = [Settings.DataDir,'/',num2str(y),'/jra3q_t_',num2str(y),sprintf('%02d',m),sprintf('%02d',d),'.nc'];

  if exist(FileName,'file'); FileList{end+1} = FileName; end

end; clear iDay y m d FileName

if numel(FileList) == 0; Model.Error = 2; return; end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%load the data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for iFile=1:1:numel(FileList);
  
  %retain the data from the last file
  if iFile > 1; DataSoFar = Data; end

  %get the data for this day
  Data = rCDF(FileList{iFile});

  %convert time to Matlab time
  Data.time = datenum(1900,1,1,Data.time,0,0);

  %store
  if iFile ==1; Store = Data;
  else          Store = cat_struct(Store,Data,1,{'lon','lat','level','MetaData'});
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%reformat for analysis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%output format:
%struct called Model
%containing fields:
%Lon   - 1d. Runs from -180 to +180
%Lat   - 1d
%Time  - 1d
%Prs   - 1d
%T     - 4d, time x lon x lat x pressure

Model.Lon  = Store.lon;
Model.Lat  = Store.lat;
Model.Time = Store.time;
Model.T    = permute(Store.t,[1,4,3,2]); 
Model.Prs  = Store.pressure(end-56:1:end)./100; %includes conversion to hPa


%adjust so that pressure scale is ascending
Model.Prs = Model.Prs(      end:-1:1);
Model.T   = Model.T(  :,:,:,end:-1:1);

%change longitudes to run from -180 to +180
Model.Lon(Model.Lon > 180) = Model.Lon(Model.Lon > 180)-360;
[~,Order] = sort(Model.Lon,'ascend');
Model.Lon = Model.Lon(Order);
Model.T = Model.T(:,Order,:,:);

%top level is all NaNs in my testing, so remove it
Model.T = Model.T(:,:,:,2:end-1);
Model.Prs = Model.Prs(2:end-1); 
%success!
Model.Error = 0;
return


