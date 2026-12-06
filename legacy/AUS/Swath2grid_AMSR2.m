% Project all AMSR2 swaths of a day in an Ascending and Descending grid file
% Edge of swath removed
% Adapted to read NetCDF4 files
% Day selecetion is variable now and should be lined up with JAXA approach

clear; clc;

Band = 1; %1: C-band, 2: X-band

% Change this directory info
Dir_LPRM='D:\01.Original\AMSR2\LPRM\LPRM_AMSR2_SOILM2.001\';
if Band == 1 % C-Band
    Dir_GRID='LPRM_Grid_C\';    
else
    Dir_GRID='LPRM_Grid\';    
end

% Prepare global map
rows=720; cols=1440;

% Loop over path (Ascending and Descending)
for pat=[1:2]
    if pat==1
        Path='D';
    elseif pat==2
        Path='A';
    end
    % Loop over years
    for yy=[2015]
        % Loop over days
        for dy=[114:365] % Change to 1:366
            % Loop over variables %1:sm6.9 2:sm7.3 3:sm10.7 4:od6.9 5:od7.3 % 6:od10.7 7:stdsm6.9 8:stdsm7.3 9:stdsm10.7 10:lst 11:scantime 12:rfi
            if Band == 1 % C-Band
                varIdx = [1 4 7 10 11 12];
            else
                varIdx = [3 6 9 10 11 12];
            end
            
            for jj = varIdx
                if jj==1, var='soil_moisture_c1'; vari='sm6';
                elseif jj==2, var='soil_moisture_c2'; vari='sm7';
                elseif jj==3, var='soil_moisture_x'; vari='sm10';
                elseif jj==4, var='opt_depth_c1'; vari='od6';
                elseif jj==5, var='opt_depth_c2'; vari='od7';
                elseif jj==6, var='opt_depth_x'; vari='od10';
                elseif jj==7, var='soil_moisture_c1_error'; vari='stdsm6';
                elseif jj==8, var='soil_moisture_c1_error'; vari='stdsm7';
                elseif jj==9, var='soil_moisture_x_error'; vari='stdsm10';
                elseif jj==10, var='ts'; vari='lst';
                elseif jj==11, var='scantime'; vari='scantime';
                elseif jj==12, var='rfi_code1'; vari='rfi';
                end
                disp([vari])
                close all hidden
                % List files for previous, current and next UTC day
                matdate=datenum(yy,0,dy);
                % Prepare name of file
                day0=datestr(matdate-1,'yyyymmdd');
                day1=datestr(matdate,'yyyymmdd');
                day2=datestr(matdate+1,'yyyymmdd');
                % Day of the year
                doy0=datenum(str2num(day0(1:4)),str2num(day0(5:6)),str2num(day0(7:8)))-datenum(str2num(day0(1:4)),0,0);
                doy1=datenum(str2num(day1(1:4)),str2num(day1(5:6)),str2num(day1(7:8)))-datenum(str2num(day1(1:4)),0,0);
                doy2=datenum(str2num(day2(1:4)),str2num(day2(5:6)),str2num(day2(7:8)))-datenum(str2num(day2(1:4)),0,0);
                % List all files in the previous days
                d1=dir([Dir_LPRM,day0(1:4),'\',num2str(doy0,'%03d'),'\LPRM-AMSR2_L2_',Path,'_SOILM2_V001_',day0,'*.nc4']);
                if isempty(d1)==1
                    d=[];
                else
                    d=d1(length(d1));
                end
                clear d1
                % Add files of the current day
                d=[d; dir([Dir_LPRM,day1(1:4),'\',num2str(doy1,'%03d'),'\LPRM-AMSR2_L2_',Path,'_SOILM2_V001_',day1,'*.nc4'])];
                % Add files of the next day
                d1=dir([Dir_LPRM,day2(1:4),'\',num2str(doy2,'%03d'),'\LPRM-AMSR2_L2_',Path,'_SOILM2_V001_',day2,'*.nc4']);
                if isempty(d1)==1
                else
                    d=[d;d1(1)];
                end
                clear d1
                % Check the amount of files
                nfiles=length(d);
                if nfiles<1, disp(['no files for day: ',day1]), continue, end

                % Create empty matrix for RFI (based on counts, not averaging)
                if jj==12, dcount=zeros(rows,cols); else end
                % Loop over swaths
                datm=-99*ones(rows,cols,'single'); dNmax=zeros(rows,cols,'int16');
                for ii=1:nfiles
                    % Current filename
                    names=d(ii).name;
                    % Current directory
                    if strcmp(names(29:36),day0)==1
                        names=[Dir_LPRM,day0(1:4),'\',num2str(doy0,'%03d'),'\',names];
                    elseif strcmp(names(29:36),day1)==1
                        names=[Dir_LPRM,day1(1:4),'\',num2str(doy1,'%03d'),'\',names];
                    elseif strcmp(names(29:36),day2)==1
                        names=[Dir_LPRM,day2(1:4),'\',num2str(doy2,'%03d'),'\',names];
                    end
                    
                    % Temporary grid files (for averaging)
                    if jj<=11
                        dsum=zeros(rows,cols,'single');
                        dN=zeros(rows,cols,'int16');
                    else
                    end
                    % Load data from NetCDF4 file (Latitude; Longitude and var)
                    lat=ncread(names,'Latitude');
                    lon=ncread(names,'Longitude');
                    dat=ncread(names,var); dims=size(dat);
                    % Strip borders of swath (sensor views satellite)
                    dat([1:20],:)=NaN; dat([(dims(1,1)-20):dims(1,1)],:)=-NaN;
                    % Read scantime for each variable (determine UTC day)
                    UTC=ncread(names,'scantime');
                    % Remove no observations, flags and outside range
                    if jj<=11
                        f=find(isnan(dat) | isnan(UTC) | lat>90 | lat<-90 | lon<-180 | lon>180);
                    elseif jj==12
                        f=find(dat==0| isnan(UTC) | lat>90 | lat<-90 | lon<-180 | lon>180);
                    end
                    dat(f)=[]; lat(f)=[]; lon(f)=[]; UTC(f)=[];
                    % Transpone to allow datevec command (and trace index)
                    dat=dat'; lat=lat'; lon=lon'; UTC=UTC';
                    % Observation days in UTC
                    UTC=datevec(datenum(1993,1,1,0,0,UTC)); UTC=UTC(:,3);
                    % Remove data n different UTC day
                    f=find(UTC<str2num(day1(7:8)) | UTC>str2num(day1(7:8))); dat(f)=[]; lat(f)=[]; lon(f)=[]; clear UTC
                    % determine grid box
                    c=int16(ceil((lon-(-180))./0.25)); c(c==0)=1;
                    r=int16(ceil(((90)-lat)./0.25)); r(r==0)=1;
                    % Put in global matrix
                    if jj<=11 % Average
                        for i=1:length(dat)
                            % Add sum and total results
                            dsum(r(i),c(i))=dsum(r(i),c(i))+single(dat(i)); % single
                            dN(r(i),c(i))=dN(r(i),c(i))+1; % int16
                        end
                    elseif jj==12 % Use highest count (RFI in 10.7 GHz)
                        for i=1:length(dat)
                            if dat(i)==3 % Contains an coastal effect, open water effect and RFI in X-band
                                dcount(r(i),c(i))=1;
                            else
                            end
                        end
                    end
                    % Put in global map
                    if jj<=11
                        % Average (sum/N), overwrite if number of observations in box is greater then what was already there
                        f=dN>dNmax; datm(f)=dsum(f)./single(dN(f)); dNmax(f)=dN(f);
                    else
                    end
                end % end swaths
                % Rename dat to the variable
                if jj<=11
                    eval([vari,'=datm;'])
                elseif jj==12
                    eval([vari,'=dcount;'])
                end
                clear dat datm dcount dN dNmax c r lat lon f
            end % End loop over variables
            
            if isempty(d)==1
            else
                % Mask frozen regions and remove -99 values
                if Band == 1 % C-Band
                    sm6(lst<273.15 | sm6==-99 | isnan(sm6))=NaN;
                    od6(isnan(od6) | od6==-99)=NaN;
                    stdsm6(lst<273.15 | stdsm6==-99 | isnan(stdsm6))=NaN;
                    lst(lst<273.15 | lst==-99 | isnan(lst))=NaN;
                    scantime(scantime==-99 | isnan(scantime))=NaN;
                    rfi(rfi==-99 | isnan(rfi))=NaN;
                    % Save gridded data needed for the research (this moment in time)
                    save([Dir_GRID,Path,'\LPRM_AMSR2_',day1,'.mat'],'sm6','od6','stdsm6','lst','scantime','rfi')
                    clear sm6 od6 stdsm6 lst scantime rfi
                else
                    sm10(lst<273.15 | sm10==-99 | isnan(sm10))=NaN;
                    od10(isnan(od10) | od10==-99)=NaN;
                    stdsm10(lst<273.15 | stdsm10==-99 | isnan(stdsm10))=NaN;
                    lst(lst<273.15 | lst==-99 | isnan(lst))=NaN;
                    scantime(scantime==-99 | isnan(scantime))=NaN;
                    rfi(rfi==-99 | isnan(rfi))=NaN;
                    % Save gridded data needed for the research (this moment in time)
                    save([Dir_GRID,Path,'\LPRM_AMSR2_',day1,'.mat'],'sm10','od10','stdsm10','lst','scantime','rfi')
                    clear sm10 od10 stdsm10 lst scantime rfi                    
                end
            end
        end % End loop over days
    end % End loop over years
end % End loop over path