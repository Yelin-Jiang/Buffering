
begin
;;;Define Paths to the LENS2 ensemble data
;;;----------------------------------------------------------------------------------------------
  LENS2_ensemble_path = "/data2/yjiang/derived_variables/"

;;;----------------------------------------------------------------------------------------------
;;;Load and read pre-processing data
;;;SST, Soil Moisture, Precipitation, ET, and Precipitation minus ET
;;;----------------------------------------------------------------------------------------------
  f_SST_mean = addfiles(LENS2_ensemble_path + "/SST/b.e21.f09_g17.LE2-MEAN.cam.h0.SST.185001-210012.nc", "r")
  f_soilwater_mean = addfiles(LENS2_ensemble_path + "/SOILWATER_200CM/b.e21.f09_g17.LE2-MEAN.clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  f_soilwater_std  = addfiles(LENS2_ensemble_path + "/SOILWATER_200CM/b.e21.f09_g17.LE2-STD1.clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  SST_mean = f_SST_mean[:]->SST(:,:,:)
  soilwater_mean= f_soilwater_mean[:]->SOILWATER_200CM(:,:,:)
  soilwater_std = f_soilwater_std[:]->SOILWATER_200CM(:,:,:)
  soilwater_std = where(soilwater_std.eq.0,soilwater_std@_FillValue,soilwater_std)

;;;----------------------------------------------------------------------------------------------
;;;Extract geographical information of CESM at f09 spatial resolution
;;;----------------------------------------------------------------------------------------------
  lat = f_SST_mean[:]->lat
  lon = f_SST_mean[:]->lon 
  ; Find the indices for Nino3.4 (5N-5S, 170W-120W) (190°–240° for 170°W–120°W in 0-360 system)
  lat_Nino34 = ind(lat .ge. -5 .and. lat .le. 5)
  lon_Nino34 = ind(lon .ge. 190 .and. lon .le. 240)

;;;----------------------------------------------------------------------------------------------
;;;Sub-region 2
;;;----------------------------------------------------------------------------------------------
  lat_Subregion = ind(lat .ge. 26.5 .and. lat .le. 36)
  lon_Subregion = ind(lon .ge. 240 .and. lon .le. 261.5)
  ; Calculate the cosine of latitude values
  rad=4.0*atan(1.0)/180.0
  clat_CESM= cos(lat*rad)

  LaNina_Total_Event_1930_1969_ID = 0
  LaNina_Total_Event_2030_2069_ID = 0

  LaNina_Events_1930_1969_soilwater_Yr0JJA = new((/100/), "float")
  LaNina_Events_2030_2069_soilwater_Yr0JJA = new((/100/), "float")
  LaNina_Events_1930_1969_soilwater_Yr0SON = new((/100/), "float")
  LaNina_Events_2030_2069_soilwater_Yr0SON = new((/100/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1DJF = new((/100/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1DJF = new((/100/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1MAM = new((/100/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1MAM = new((/100/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1JJA = new((/100/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1JJA = new((/100/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1SON = new((/100/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1SON = new((/100/), "float")

  LaNina_Events_1930_1969_precipitation_Yr0JJA = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_Yr0JJA = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_Yr0SON = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_Yr0SON = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_Yr1DJF = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_Yr1DJF = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_Yr1MAM = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_Yr1MAM = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_Yr1JJA = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_Yr1JJA = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_Yr1SON = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_Yr1SON = new((/100/), "float")

  LaNina_Events_1930_1969_et_Yr0JJA = new((/100/), "float")
  LaNina_Events_2030_2069_et_Yr0JJA = new((/100/), "float")
  LaNina_Events_1930_1969_et_Yr0SON = new((/100/), "float")
  LaNina_Events_2030_2069_et_Yr0SON = new((/100/), "float")
  LaNina_Events_1930_1969_et_Yr1DJF = new((/100/), "float")
  LaNina_Events_2030_2069_et_Yr1DJF = new((/100/), "float")
  LaNina_Events_1930_1969_et_Yr1MAM = new((/100/), "float")
  LaNina_Events_2030_2069_et_Yr1MAM = new((/100/), "float")
  LaNina_Events_1930_1969_et_Yr1JJA = new((/100/), "float")
  LaNina_Events_2030_2069_et_Yr1JJA = new((/100/), "float")
  LaNina_Events_1930_1969_et_Yr1SON = new((/100/), "float")
  LaNina_Events_2030_2069_et_Yr1SON = new((/100/), "float")

  LaNina_Events_1930_1969_precipitation_minus_et_Yr0JJA = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_minus_et_Yr0JJA = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_minus_et_Yr0SON = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_minus_et_Yr0SON = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1DJF = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1DJF = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1MAM = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1MAM = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1JJA = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1JJA = new((/100/), "float")
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1SON = new((/100/), "float")
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1SON = new((/100/), "float")

  n_members = 50
do member =1 , n_members
  member_id = tostring_with_format(member, "%.3d")
  print("----------------------------------------------------------------------------------------------")
  print("Processing ensemble member: "+member_id)
  print("----------------------------------------------------------------------------------------------")

   ; Load data for the current ensemble member
   LENS2_SOILWATER     = addfiles(LENS2_ensemble_path + "/SOILWATER_200CM/b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
   LENS2_PRECIPITATION = addfiles(LENS2_ensemble_path + "/PRECIPITATION/b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.PRECIPITATION.185001-210012.nc", "r")
   LENS2_ET            = addfiles(LENS2_ensemble_path + "/ET/b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.ET.185001-210012.nc", "r")
   LENS2_PRECIPITATION_minus_ET = addfiles(LENS2_ensemble_path + "/PRECIPITATION_minus_ET/b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.PRECIPITATION_minus_ET.185001-210012.nc", "r")
   LENS2_SST           = addfiles(LENS2_ensemble_path + "/SST/b.e21.f09_g17.LE2-" + member_id + ".cam.h0.SST.185001-210012.nc", "r")

   soilwater=LENS2_SOILWATER[:]->SOILWATER_200CM(:,:,:)
   precipitation=LENS2_PRECIPITATION[:]->RAIN(:,:,:)
   et=LENS2_ET[:]->QVEGE(:,:,:)
   precipitation_minus_et=LENS2_PRECIPITATION_minus_ET[:]->RAIN(:,:,:)
   SST=LENS2_SST[:]->SST(:,:,:)

   ; Calculate SST anomalies and Niño 3.4 index
   SST_anomaly = SST - SST_mean
   copy_VarCoords(SST,SST_anomaly)
   Nino34= dim_avg_n_Wrap(SST_anomaly(:,lat_Nino34,lon_Nino34), (/1,2/))
   Nino34_runave=runave_n_Wrap(Nino34,3,0,0)

 ; Calculate area-weighted average of Z-socres in soil moisture and precipitation
   soilwater_Zscore = (soilwater-soilwater_mean)/soilwater_std
   copy_VarCoords(soilwater,soilwater_Zscore)
   soilwater_Zscore_Subregion=wgt_areaave(soilwater_Zscore(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)

  soilwater_Subregion=wgt_areaave(soilwater(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)
  precipitation_Subregion=3600*24*wgt_areaave(precipitation(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)
  et_Subregion=3600*24*wgt_areaave(et(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)
  precipitation_minus_et_Subregion=3600*24*wgt_areaave(precipitation_minus_et(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)

  Nino34_runave_DEC_1=Nino34_runave(11::12);;;1850-2100 represent ENSO for 1851-2100;2100 Null value
  Nino34_runave_DEC=Nino34_runave_DEC_1(1:249);;;1851-2099

  soilwater_Zscore_JAN=soilwater_Zscore_Subregion(0::12)
  soilwater_Zscore_FEB=soilwater_Zscore_Subregion(1::12)
  soilwater_Zscore_MAR=soilwater_Zscore_Subregion(2::12)
  soilwater_Zscore_APR=soilwater_Zscore_Subregion(3::12)
  soilwater_Zscore_MAY=soilwater_Zscore_Subregion(4::12)
  soilwater_Zscore_JUN=soilwater_Zscore_Subregion(5::12)
  soilwater_Zscore_JUL=soilwater_Zscore_Subregion(6::12)
  soilwater_Zscore_AUG=soilwater_Zscore_Subregion(7::12)
  soilwater_Zscore_SEP=soilwater_Zscore_Subregion(8::12)
  soilwater_Zscore_OCT=soilwater_Zscore_Subregion(9::12)
  soilwater_Zscore_NOV=soilwater_Zscore_Subregion(10::12)
  soilwater_Zscore_DEC=soilwater_Zscore_Subregion(11::12)
  soilwater_Zscore_MAM=(soilwater_Zscore_MAR(1:249)+soilwater_Zscore_APR(1:249)+soilwater_Zscore_MAY(1:249))/3.0;;;1951-2099
  soilwater_Zscore_JJA=(soilwater_Zscore_JUN(1:249)+soilwater_Zscore_JUL(1:249)+soilwater_Zscore_AUG(1:249))/3.0
  soilwater_Zscore_SON=(soilwater_Zscore_SEP(1:249)+soilwater_Zscore_OCT(1:249)+soilwater_Zscore_NOV(1:249))/3.0
  soilwater_Zscore_DJF=(soilwater_Zscore_DEC(0:248)+soilwater_Zscore_JAN(1:249)+soilwater_Zscore_FEB(1:249))/3.0

  soilwater_JAN=soilwater_Subregion(0::12);1850-2100
  soilwater_FEB=soilwater_Subregion(1::12)
  soilwater_MAR=soilwater_Subregion(2::12)
  soilwater_APR=soilwater_Subregion(3::12)
  soilwater_MAY=soilwater_Subregion(4::12)
  soilwater_JUN=soilwater_Subregion(5::12)
  soilwater_JUL=soilwater_Subregion(6::12)
  soilwater_AUG=soilwater_Subregion(7::12)
  soilwater_SEP=soilwater_Subregion(8::12)
  soilwater_OCT=soilwater_Subregion(9::12)
  soilwater_NOV=soilwater_Subregion(10::12)
  soilwater_DEC=soilwater_Subregion(11::12)
  soilwater_MAM=(soilwater_MAR(1:249)+soilwater_APR(1:249)+soilwater_MAY(1:249))/3.0;;;1951-2099
  soilwater_JJA=(soilwater_JUN(1:249)+soilwater_JUL(1:249)+soilwater_AUG(1:249))/3.0
  soilwater_SON=(soilwater_SEP(1:249)+soilwater_OCT(1:249)+soilwater_NOV(1:249))/3.0
  soilwater_DJF=(soilwater_DEC(0:248)+soilwater_JAN(1:249)+soilwater_FEB(1:249))/3.0

  precipitation_JAN=precipitation_Subregion(0::12);1850-2100
  precipitation_FEB=precipitation_Subregion(1::12)
  precipitation_MAR=precipitation_Subregion(2::12)
  precipitation_APR=precipitation_Subregion(3::12)
  precipitation_MAY=precipitation_Subregion(4::12)
  precipitation_JUN=precipitation_Subregion(5::12)
  precipitation_JUL=precipitation_Subregion(6::12)
  precipitation_AUG=precipitation_Subregion(7::12)
  precipitation_SEP=precipitation_Subregion(8::12)
  precipitation_OCT=precipitation_Subregion(9::12)
  precipitation_NOV=precipitation_Subregion(10::12)
  precipitation_DEC=precipitation_Subregion(11::12)
  precipitation_MAM=(precipitation_MAR(1:249)+precipitation_APR(1:249)+precipitation_MAY(1:249))/3.0;;;1951-2099
  precipitation_JJA=(precipitation_JUN(1:249)+precipitation_JUL(1:249)+precipitation_AUG(1:249))/3.0
  precipitation_SON=(precipitation_SEP(1:249)+precipitation_OCT(1:249)+precipitation_NOV(1:249))/3.0
  precipitation_DJF=(precipitation_DEC(0:248)+precipitation_JAN(1:249)+precipitation_FEB(1:249))/3.0

  et_JAN=et_Subregion(0::12);1850-2100
  et_FEB=et_Subregion(1::12)
  et_MAR=et_Subregion(2::12)
  et_APR=et_Subregion(3::12)
  et_MAY=et_Subregion(4::12)
  et_JUN=et_Subregion(5::12)
  et_JUL=et_Subregion(6::12)
  et_AUG=et_Subregion(7::12)
  et_SEP=et_Subregion(8::12)
  et_OCT=et_Subregion(9::12)
  et_NOV=et_Subregion(10::12)
  et_DEC=et_Subregion(11::12)
  et_MAM=(et_MAR(1:249)+et_APR(1:249)+et_MAY(1:249))/3.0;;;1951-2099
  et_JJA=(et_JUN(1:249)+et_JUL(1:249)+et_AUG(1:249))/3.0
  et_SON=(et_SEP(1:249)+et_OCT(1:249)+et_NOV(1:249))/3.0
  et_DJF=(et_DEC(0:248)+et_JAN(1:249)+et_FEB(1:249))/3.0

  precipitation_minus_et_JAN=precipitation_minus_et_Subregion(0::12);1850-2100
  precipitation_minus_et_FEB=precipitation_minus_et_Subregion(1::12)
  precipitation_minus_et_MAR=precipitation_minus_et_Subregion(2::12)
  precipitation_minus_et_APR=precipitation_minus_et_Subregion(3::12)
  precipitation_minus_et_MAY=precipitation_minus_et_Subregion(4::12)
  precipitation_minus_et_JUN=precipitation_minus_et_Subregion(5::12)
  precipitation_minus_et_JUL=precipitation_minus_et_Subregion(6::12)
  precipitation_minus_et_AUG=precipitation_minus_et_Subregion(7::12)
  precipitation_minus_et_SEP=precipitation_minus_et_Subregion(8::12)
  precipitation_minus_et_OCT=precipitation_minus_et_Subregion(9::12)
  precipitation_minus_et_NOV=precipitation_minus_et_Subregion(10::12)
  precipitation_minus_et_DEC=precipitation_minus_et_Subregion(11::12)
  precipitation_minus_et_MAM=(precipitation_minus_et_MAR(1:249)+precipitation_minus_et_APR(1:249)+precipitation_minus_et_MAY(1:249))/3.0;;;1951-2099
  precipitation_minus_et_JJA=(precipitation_minus_et_JUN(1:249)+precipitation_minus_et_JUL(1:249)+precipitation_minus_et_AUG(1:249))/3.0
  precipitation_minus_et_SON=(precipitation_minus_et_SEP(1:249)+precipitation_minus_et_OCT(1:249)+precipitation_minus_et_NOV(1:249))/3.0
  precipitation_minus_et_DJF=(precipitation_minus_et_DEC(0:248)+precipitation_minus_et_JAN(1:249)+precipitation_minus_et_FEB(1:249))/3.0

  LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr1SON = new((/10/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1SON = new((/10/), "float")

  LaNina_1930_1969_precipitation_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_2030_2069_precipitation_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_1930_1969_precipitation_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_2030_2069_precipitation_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_1930_1969_precipitation_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_2030_2069_precipitation_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_1930_1969_precipitation_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_2030_2069_precipitation_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_1930_1969_precipitation_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_2030_2069_precipitation_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_1930_1969_precipitation_Oneensemble_Yr1SON = new((/10/), "float")
  LaNina_2030_2069_precipitation_Oneensemble_Yr1SON = new((/10/), "float")

  LaNina_1930_1969_et_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_2030_2069_et_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_1930_1969_et_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_2030_2069_et_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_1930_1969_et_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_2030_2069_et_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_1930_1969_et_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_2030_2069_et_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_1930_1969_et_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_2030_2069_et_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_1930_1969_et_Oneensemble_Yr1SON = new((/10/), "float")
  LaNina_2030_2069_et_Oneensemble_Yr1SON = new((/10/), "float")

  LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0JJA = new((/10/), "float")
  LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0SON = new((/10/), "float")
  LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1DJF = new((/10/), "float")
  LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1MAM = new((/10/), "float")
  LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1JJA = new((/10/), "float")
  LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1SON = new((/10/), "float")
  LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1SON = new((/10/), "float")

;;; 1930_1969
   LaNina_k_1930_1969=0
    do i = 79, 117
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .gt. 0.75  .and. soilwater_JJA(i) .gt. 428 .and. soilwater_JJA(i) .lt. 440) then

    LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA(LaNina_k_1930_1969)=soilwater_JJA(i)
    LaNina_1930_1969_soilwater_Oneensemble_Yr0SON(LaNina_k_1930_1969)=soilwater_SON(i)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1DJF(LaNina_k_1930_1969)=soilwater_DJF(i+1)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM(LaNina_k_1930_1969)=soilwater_MAM(i+1)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA(LaNina_k_1930_1969)=soilwater_JJA(i+1)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1SON(LaNina_k_1930_1969)=soilwater_SON(i+1)

    LaNina_1930_1969_precipitation_Oneensemble_Yr0JJA(LaNina_k_1930_1969)=precipitation_JJA(i)
    LaNina_1930_1969_precipitation_Oneensemble_Yr0SON(LaNina_k_1930_1969)=precipitation_SON(i)
    LaNina_1930_1969_precipitation_Oneensemble_Yr1DJF(LaNina_k_1930_1969)=precipitation_DJF(i+1)
    LaNina_1930_1969_precipitation_Oneensemble_Yr1MAM(LaNina_k_1930_1969)=precipitation_MAM(i+1)
    LaNina_1930_1969_precipitation_Oneensemble_Yr1JJA(LaNina_k_1930_1969)=precipitation_JJA(i+1)
    LaNina_1930_1969_precipitation_Oneensemble_Yr1SON(LaNina_k_1930_1969)=precipitation_SON(i+1)

    LaNina_1930_1969_et_Oneensemble_Yr0JJA(LaNina_k_1930_1969)=et_JJA(i)
    LaNina_1930_1969_et_Oneensemble_Yr0SON(LaNina_k_1930_1969)=et_SON(i)
    LaNina_1930_1969_et_Oneensemble_Yr1DJF(LaNina_k_1930_1969)=et_DJF(i+1)
    LaNina_1930_1969_et_Oneensemble_Yr1MAM(LaNina_k_1930_1969)=et_MAM(i+1)
    LaNina_1930_1969_et_Oneensemble_Yr1JJA(LaNina_k_1930_1969)=et_JJA(i+1)
    LaNina_1930_1969_et_Oneensemble_Yr1SON(LaNina_k_1930_1969)=et_SON(i+1)

    LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0JJA(LaNina_k_1930_1969)=precipitation_minus_et_JJA(i)
    LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0SON(LaNina_k_1930_1969)=precipitation_minus_et_SON(i)
    LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1DJF(LaNina_k_1930_1969)=precipitation_minus_et_DJF(i+1)
    LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1MAM(LaNina_k_1930_1969)=precipitation_minus_et_MAM(i+1)
    LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1JJA(LaNina_k_1930_1969)=precipitation_minus_et_JJA(i+1)
    LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1SON(LaNina_k_1930_1969)=precipitation_minus_et_SON(i+1)

    LaNina_k_1930_1969=LaNina_k_1930_1969+1
       end if
    end do

  if LaNina_k_1930_1969 .gt. 0 then
  LaNina_Events_1930_1969_soilwater_Yr0JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA)
  LaNina_Events_1930_1969_soilwater_Yr0SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr0SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr0SON)
  LaNina_Events_1930_1969_soilwater_Yr1DJF(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1DJF(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1DJF)
  LaNina_Events_1930_1969_soilwater_Yr1MAM(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM)
  LaNina_Events_1930_1969_soilwater_Yr1JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA)
  LaNina_Events_1930_1969_soilwater_Yr1SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1SON)

  LaNina_Events_1930_1969_precipitation_Yr0JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_Oneensemble_Yr0JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_Oneensemble_Yr0JJA)
  LaNina_Events_1930_1969_precipitation_Yr0SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_Oneensemble_Yr0SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_Oneensemble_Yr0SON)
  LaNina_Events_1930_1969_precipitation_Yr1DJF(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_Oneensemble_Yr1DJF(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_Oneensemble_Yr1DJF)
  LaNina_Events_1930_1969_precipitation_Yr1MAM(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_Oneensemble_Yr1MAM(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_Oneensemble_Yr1MAM)
  LaNina_Events_1930_1969_precipitation_Yr1JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_Oneensemble_Yr1JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_Oneensemble_Yr1JJA)
  LaNina_Events_1930_1969_precipitation_Yr1SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_Oneensemble_Yr1SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_Oneensemble_Yr1SON)

  LaNina_Events_1930_1969_et_Yr0JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_et_Oneensemble_Yr0JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_et_Oneensemble_Yr0JJA)
  LaNina_Events_1930_1969_et_Yr0SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_et_Oneensemble_Yr0SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_et_Oneensemble_Yr0SON)
  LaNina_Events_1930_1969_et_Yr1DJF(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_et_Oneensemble_Yr1DJF(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_et_Oneensemble_Yr1DJF)
  LaNina_Events_1930_1969_et_Yr1MAM(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_et_Oneensemble_Yr1MAM(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_et_Oneensemble_Yr1MAM)
  LaNina_Events_1930_1969_et_Yr1JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_et_Oneensemble_Yr1JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_et_Oneensemble_Yr1JJA)
  LaNina_Events_1930_1969_et_Yr1SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_et_Oneensemble_Yr1SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_et_Oneensemble_Yr1SON)

  LaNina_Events_1930_1969_precipitation_minus_et_Yr0JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0JJA)
  LaNina_Events_1930_1969_precipitation_minus_et_Yr0SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr0SON)
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1DJF(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1DJF(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1DJF)
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1MAM(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1MAM(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1MAM)
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1JJA)
  LaNina_Events_1930_1969_precipitation_minus_et_Yr1SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_precipitation_minus_et_Oneensemble_Yr1SON)

  LaNina_Total_Event_1930_1969_ID = LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969
  end if

;;;; 2030_2069
   LaNina_k_2030_2069=0
    do i = 179, 217
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .gt. 0.75 .and. soilwater_JJA(i) .gt. 430.2 .and. soilwater_JJA(i) .lt. 450) then

    LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA(LaNina_k_2030_2069)=soilwater_JJA(i)
    LaNina_2030_2069_soilwater_Oneensemble_Yr0SON(LaNina_k_2030_2069)=soilwater_SON(i)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1DJF(LaNina_k_2030_2069)=soilwater_DJF(i+1)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM(LaNina_k_2030_2069)=soilwater_MAM(i+1)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA(LaNina_k_2030_2069)=soilwater_JJA(i+1)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1SON(LaNina_k_2030_2069)=soilwater_SON(i+1)

    LaNina_2030_2069_precipitation_Oneensemble_Yr0JJA(LaNina_k_2030_2069)=precipitation_JJA(i)
    LaNina_2030_2069_precipitation_Oneensemble_Yr0SON(LaNina_k_2030_2069)=precipitation_SON(i)
    LaNina_2030_2069_precipitation_Oneensemble_Yr1DJF(LaNina_k_2030_2069)=precipitation_DJF(i+1)
    LaNina_2030_2069_precipitation_Oneensemble_Yr1MAM(LaNina_k_2030_2069)=precipitation_MAM(i+1)
    LaNina_2030_2069_precipitation_Oneensemble_Yr1JJA(LaNina_k_2030_2069)=precipitation_JJA(i+1)
    LaNina_2030_2069_precipitation_Oneensemble_Yr1SON(LaNina_k_2030_2069)=precipitation_SON(i+1)

    LaNina_2030_2069_et_Oneensemble_Yr0JJA(LaNina_k_2030_2069)=et_JJA(i)
    LaNina_2030_2069_et_Oneensemble_Yr0SON(LaNina_k_2030_2069)=et_SON(i)
    LaNina_2030_2069_et_Oneensemble_Yr1DJF(LaNina_k_2030_2069)=et_DJF(i+1)
    LaNina_2030_2069_et_Oneensemble_Yr1MAM(LaNina_k_2030_2069)=et_MAM(i+1)
    LaNina_2030_2069_et_Oneensemble_Yr1JJA(LaNina_k_2030_2069)=et_JJA(i+1)
    LaNina_2030_2069_et_Oneensemble_Yr1SON(LaNina_k_2030_2069)=et_SON(i+1)

    LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0JJA(LaNina_k_2030_2069)=precipitation_minus_et_JJA(i)
    LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0SON(LaNina_k_2030_2069)=precipitation_minus_et_SON(i)
    LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1DJF(LaNina_k_2030_2069)=precipitation_minus_et_DJF(i+1)
    LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1MAM(LaNina_k_2030_2069)=precipitation_minus_et_MAM(i+1)
    LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1JJA(LaNina_k_2030_2069)=precipitation_minus_et_JJA(i+1)
    LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1SON(LaNina_k_2030_2069)=precipitation_minus_et_SON(i+1)

    LaNina_k_2030_2069=LaNina_k_2030_2069+1
       end if
    end do

  if LaNina_k_2030_2069 .gt. 0 then

  LaNina_Events_2030_2069_soilwater_Yr0JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA)
  LaNina_Events_2030_2069_soilwater_Yr0SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr0SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr0SON)
  LaNina_Events_2030_2069_soilwater_Yr1DJF(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1DJF(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1DJF)
  LaNina_Events_2030_2069_soilwater_Yr1MAM(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM)
  LaNina_Events_2030_2069_soilwater_Yr1JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA)
  LaNina_Events_2030_2069_soilwater_Yr1SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1SON)

  LaNina_Events_2030_2069_precipitation_Yr0JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_Oneensemble_Yr0JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_Oneensemble_Yr0JJA)
  LaNina_Events_2030_2069_precipitation_Yr0SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_Oneensemble_Yr0SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_Oneensemble_Yr0SON)
  LaNina_Events_2030_2069_precipitation_Yr1DJF(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_Oneensemble_Yr1DJF(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_Oneensemble_Yr1DJF)
  LaNina_Events_2030_2069_precipitation_Yr1MAM(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_Oneensemble_Yr1MAM(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_Oneensemble_Yr1MAM)
  LaNina_Events_2030_2069_precipitation_Yr1JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_Oneensemble_Yr1JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_Oneensemble_Yr1JJA)
  LaNina_Events_2030_2069_precipitation_Yr1SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_Oneensemble_Yr1SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_Oneensemble_Yr1SON)

  LaNina_Events_2030_2069_et_Yr0JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_et_Oneensemble_Yr0JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_et_Oneensemble_Yr0JJA)
  LaNina_Events_2030_2069_et_Yr0SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_et_Oneensemble_Yr0SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_et_Oneensemble_Yr0SON)
  LaNina_Events_2030_2069_et_Yr1DJF(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_et_Oneensemble_Yr1DJF(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_et_Oneensemble_Yr1DJF)
  LaNina_Events_2030_2069_et_Yr1MAM(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_et_Oneensemble_Yr1MAM(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_et_Oneensemble_Yr1MAM)
  LaNina_Events_2030_2069_et_Yr1JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_et_Oneensemble_Yr1JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_et_Oneensemble_Yr1JJA)
  LaNina_Events_2030_2069_et_Yr1SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_et_Oneensemble_Yr1SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_et_Oneensemble_Yr1SON)

  LaNina_Events_2030_2069_precipitation_minus_et_Yr0JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0JJA)
  LaNina_Events_2030_2069_precipitation_minus_et_Yr0SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr0SON)
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1DJF(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1DJF(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1DJF)
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1MAM(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1MAM(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1MAM)
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1JJA)
  LaNina_Events_2030_2069_precipitation_minus_et_Yr1SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_precipitation_minus_et_Oneensemble_Yr1SON)

  LaNina_Total_Event_2030_2069_ID = LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069
  end if

end do

 print(LaNina_Events_1930_1969_soilwater_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1))

 print(LaNina_Events_1930_1969_precipitation_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_2030_2069_precipitation_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1))

 print(LaNina_Events_1930_1969_et_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_et_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_et_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_et_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_et_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_et_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_2030_2069_et_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_et_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_et_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_et_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_et_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_et_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1))

 print(LaNina_Events_1930_1969_precipitation_minus_et_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_minus_et_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_minus_et_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_minus_et_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_minus_et_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_precipitation_minus_et_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_2030_2069_precipitation_minus_et_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_minus_et_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_minus_et_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_minus_et_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_minus_et_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_precipitation_minus_et_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1)) 

p_soilwater_Yr0JJA=kolsm2_n(LaNina_Events_1930_1969_soilwater_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_soilwater_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_soilwater_Yr0JJA)
p_soilwater_Yr0SON=kolsm2_n(LaNina_Events_1930_1969_soilwater_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_soilwater_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_soilwater_Yr0SON)
p_soilwater_Yr1DJF=kolsm2_n(LaNina_Events_1930_1969_soilwater_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_soilwater_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_soilwater_Yr1DJF)
p_soilwater_Yr1MAM=kolsm2_n(LaNina_Events_1930_1969_soilwater_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_soilwater_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_soilwater_Yr1MAM)
p_soilwater_Yr1JJA=kolsm2_n(LaNina_Events_1930_1969_soilwater_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_soilwater_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_soilwater_Yr1JJA)
p_soilwater_Yr1SON=kolsm2_n(LaNina_Events_1930_1969_soilwater_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_soilwater_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_soilwater_Yr1SON)

p_precipitation_Yr0JJA=kolsm2_n(LaNina_Events_1930_1969_precipitation_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_Yr0JJA)
p_precipitation_Yr0SON=kolsm2_n(LaNina_Events_1930_1969_precipitation_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_Yr0SON)
p_precipitation_Yr1DJF=kolsm2_n(LaNina_Events_1930_1969_precipitation_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_Yr1DJF)
p_precipitation_Yr1MAM=kolsm2_n(LaNina_Events_1930_1969_precipitation_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_Yr1MAM)
p_precipitation_Yr1JJA=kolsm2_n(LaNina_Events_1930_1969_precipitation_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_Yr1JJA)
p_precipitation_Yr1SON=kolsm2_n(LaNina_Events_1930_1969_precipitation_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_Yr1SON)


p_et_Yr0JJA=kolsm2_n(LaNina_Events_1930_1969_et_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_et_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_et_Yr0JJA)
p_et_Yr0SON=kolsm2_n(LaNina_Events_1930_1969_et_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_et_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_et_Yr0SON)
p_et_Yr1DJF=kolsm2_n(LaNina_Events_1930_1969_et_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_et_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_et_Yr1DJF)
p_et_Yr1MAM=kolsm2_n(LaNina_Events_1930_1969_et_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_et_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_et_Yr1MAM)
p_et_Yr1JJA=kolsm2_n(LaNina_Events_1930_1969_et_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_et_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_et_Yr1JJA)
p_et_Yr1SON=kolsm2_n(LaNina_Events_1930_1969_et_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_et_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_et_Yr1SON)

p_precipitation_minus_et_Yr0JJA=kolsm2_n(LaNina_Events_1930_1969_precipitation_minus_et_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_minus_et_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_minus_et_Yr0JJA)
p_precipitation_minus_et_Yr0SON=kolsm2_n(LaNina_Events_1930_1969_precipitation_minus_et_Yr0SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_minus_et_Yr0SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_minus_et_Yr0SON)
p_precipitation_minus_et_Yr1DJF=kolsm2_n(LaNina_Events_1930_1969_precipitation_minus_et_Yr1DJF(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_minus_et_Yr1DJF(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_minus_et_Yr1DJF)
p_precipitation_minus_et_Yr1MAM=kolsm2_n(LaNina_Events_1930_1969_precipitation_minus_et_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_minus_et_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_minus_et_Yr1MAM)
p_precipitation_minus_et_Yr1JJA=kolsm2_n(LaNina_Events_1930_1969_precipitation_minus_et_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_minus_et_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_minus_et_Yr1JJA)
p_precipitation_minus_et_Yr1SON=kolsm2_n(LaNina_Events_1930_1969_precipitation_minus_et_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1),LaNina_Events_2030_2069_precipitation_minus_et_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1),-1)
print(p_precipitation_minus_et_Yr1SON)

end

