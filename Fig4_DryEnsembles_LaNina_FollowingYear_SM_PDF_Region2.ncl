begin
;;;Define Paths to the LENS2 ensemble data
;;;----------------------------------------------------------------------------------------------
  LENS2_ensemble_path = "/data2/yjiang/derived_variables/"
;;;----------------------------------------------------------------------------------------------
;;;Load and read pre-processing data (ensemble mean and standard deviation)
;;;SST, Soil Moisture and Precipitation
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
  LaNina_Total_Event_1985_2024_ID = 0
  LaNina_Total_Event_2030_2069_ID = 0

  LaNina_Events_1930_1969_soilwater_Yr0JJA = new((/1000/), "float")
  LaNina_Events_1985_2024_soilwater_Yr0JJA = new((/1000/), "float")
  LaNina_Events_2030_2069_soilwater_Yr0JJA = new((/1000/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1MAM = new((/1000/), "float")
  LaNina_Events_1985_2024_soilwater_Yr1MAM = new((/1000/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1MAM = new((/1000/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1JJA = new((/1000/), "float")
  LaNina_Events_1985_2024_soilwater_Yr1JJA = new((/1000/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1JJA = new((/1000/), "float")
  LaNina_Events_1930_1969_soilwater_Yr1SON = new((/1000/), "float")
  LaNina_Events_1985_2024_soilwater_Yr1SON = new((/1000/), "float")
  LaNina_Events_2030_2069_soilwater_Yr1SON = new((/1000/), "float")

  n_members = 50
do member =1 , n_members
  member_id = tostring_with_format(member, "%.3d")
  print("----------------------------------------------------------------------------------------------")
  print("Processing ensemble member: "+member_id)
  print("----------------------------------------------------------------------------------------------")

   ; Load data for the current ensemble member
   LENS2_SOILWATER     = addfiles(LENS2_ensemble_path + "/SOILWATER_200CM/b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
   LENS2_SST           = addfiles(LENS2_ensemble_path + "/SST/b.e21.f09_g17.LE2-" + member_id + ".cam.h0.SST.185001-210012.nc", "r")
   soilwater=LENS2_SOILWATER[:]->SOILWATER_200CM(:,:,:)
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

  Nino34_runave_DEC=Nino34_runave(11::12)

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

  soilwater_JAN=soilwater_Subregion(0::12)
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

  soilwater_Zscore_JJA=(soilwater_Zscore_JUN+soilwater_Zscore_JUL+soilwater_Zscore_AUG)/3.0
  soilwater_MAM=(soilwater_MAR+soilwater_APR+soilwater_MAY)/3.0
  soilwater_JJA=(soilwater_JUN+soilwater_JUL+soilwater_AUG)/3.0
  soilwater_SON=(soilwater_SEP+soilwater_OCT+soilwater_NOV)/3.0

  LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA = new((/30/), "float")
  LaNina_1985_2024_soilwater_Oneensemble_Yr0JJA = new((/30/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA = new((/30/), "float")

  LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM = new((/30/), "float")
  LaNina_1985_2024_soilwater_Oneensemble_Yr1MAM = new((/30/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM = new((/30/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA = new((/30/), "float")
  LaNina_1985_2024_soilwater_Oneensemble_Yr1JJA = new((/30/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA = new((/30/), "float")
  LaNina_1930_1969_soilwater_Oneensemble_Yr1SON = new((/30/), "float")
  LaNina_1985_2024_soilwater_Oneensemble_Yr1SON = new((/30/), "float")
  LaNina_2030_2069_soilwater_Oneensemble_Yr1SON = new((/30/), "float")

;;; 1930_1969
   LaNina_k_1930_1969=0
    do i = 80, 120 - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .lt. -0.75) then
    LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA(LaNina_k_1930_1969)=soilwater_JJA(i)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM(LaNina_k_1930_1969)=soilwater_MAM(i+1)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA(LaNina_k_1930_1969)=soilwater_JJA(i+1)
    LaNina_1930_1969_soilwater_Oneensemble_Yr1SON(LaNina_k_1930_1969)=soilwater_SON(i+1)
    LaNina_k_1930_1969=LaNina_k_1930_1969+1
       end if
    end do

  if LaNina_k_1930_1969 .gt. 0 then
  LaNina_Events_1930_1969_soilwater_Yr0JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr0JJA)
  LaNina_Events_1930_1969_soilwater_Yr1MAM(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1MAM)
  LaNina_Events_1930_1969_soilwater_Yr1JJA(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1JJA)
  LaNina_Events_1930_1969_soilwater_Yr1SON(LaNina_Total_Event_1930_1969_ID:LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969-1)=LaNina_1930_1969_soilwater_Oneensemble_Yr1SON(:LaNina_k_1930_1969-1)
  delete(LaNina_1930_1969_soilwater_Oneensemble_Yr1SON)
  LaNina_Total_Event_1930_1969_ID = LaNina_Total_Event_1930_1969_ID+LaNina_k_1930_1969
  end if

;;; 1985_2024
   LaNina_k_1985_2024=0
    do i = 135, 175 - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .lt. -0.75) then
    LaNina_1985_2024_soilwater_Oneensemble_Yr0JJA(LaNina_k_1985_2024)=soilwater_JJA(i)
    LaNina_1985_2024_soilwater_Oneensemble_Yr1MAM(LaNina_k_1985_2024)=soilwater_MAM(i+1)
    LaNina_1985_2024_soilwater_Oneensemble_Yr1JJA(LaNina_k_1985_2024)=soilwater_JJA(i+1)
    LaNina_1985_2024_soilwater_Oneensemble_Yr1SON(LaNina_k_1985_2024)=soilwater_SON(i+1)
    LaNina_k_1985_2024=LaNina_k_1985_2024+1
       end if
    end do

  if LaNina_k_1985_2024 .gt. 0 then
  LaNina_Events_1985_2024_soilwater_Yr0JJA(LaNina_Total_Event_1985_2024_ID:LaNina_Total_Event_1985_2024_ID+LaNina_k_1985_2024-1)=LaNina_1985_2024_soilwater_Oneensemble_Yr0JJA(:LaNina_k_1985_2024-1)
  delete(LaNina_1985_2024_soilwater_Oneensemble_Yr0JJA)
  LaNina_Events_1985_2024_soilwater_Yr1MAM(LaNina_Total_Event_1985_2024_ID:LaNina_Total_Event_1985_2024_ID+LaNina_k_1985_2024-1)=LaNina_1985_2024_soilwater_Oneensemble_Yr1MAM(:LaNina_k_1985_2024-1)
  delete(LaNina_1985_2024_soilwater_Oneensemble_Yr1MAM)
  LaNina_Events_1985_2024_soilwater_Yr1JJA(LaNina_Total_Event_1985_2024_ID:LaNina_Total_Event_1985_2024_ID+LaNina_k_1985_2024-1)=LaNina_1985_2024_soilwater_Oneensemble_Yr1JJA(:LaNina_k_1985_2024-1)
  delete(LaNina_1985_2024_soilwater_Oneensemble_Yr1JJA)
  LaNina_Events_1985_2024_soilwater_Yr1SON(LaNina_Total_Event_1985_2024_ID:LaNina_Total_Event_1985_2024_ID+LaNina_k_1985_2024-1)=LaNina_1985_2024_soilwater_Oneensemble_Yr1SON(:LaNina_k_1985_2024-1)
  delete(LaNina_1985_2024_soilwater_Oneensemble_Yr1SON)
  LaNina_Total_Event_1985_2024_ID = LaNina_Total_Event_1985_2024_ID+LaNina_k_1985_2024
  end if

;;; 2030_2069
   LaNina_k_2030_2069=0
    do i = 180, 220 - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .lt. -0.75) then
    LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA(LaNina_k_2030_2069)=soilwater_JJA(i)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM(LaNina_k_2030_2069)=soilwater_MAM(i+1)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA(LaNina_k_2030_2069)=soilwater_JJA(i+1)
    LaNina_2030_2069_soilwater_Oneensemble_Yr1SON(LaNina_k_2030_2069)=soilwater_SON(i+1)
    LaNina_k_2030_2069=LaNina_k_2030_2069+1
       end if
    end do

  if LaNina_k_2030_2069 .gt. 0 then
  LaNina_Events_2030_2069_soilwater_Yr0JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr0JJA)
  LaNina_Events_2030_2069_soilwater_Yr1MAM(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1MAM)
  LaNina_Events_2030_2069_soilwater_Yr1JJA(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1JJA)
  LaNina_Events_2030_2069_soilwater_Yr1SON(LaNina_Total_Event_2030_2069_ID:LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069-1)=LaNina_2030_2069_soilwater_Oneensemble_Yr1SON(:LaNina_k_2030_2069-1)
  delete(LaNina_2030_2069_soilwater_Oneensemble_Yr1SON)
  LaNina_Total_Event_2030_2069_ID = LaNina_Total_Event_2030_2069_ID+LaNina_k_2030_2069
  end if

end do

 print(LaNina_Events_1930_1969_soilwater_Yr0JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1MAM(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1JJA(:LaNina_Total_Event_1930_1969_ID-1))
 print(LaNina_Events_1930_1969_soilwater_Yr1SON(:LaNina_Total_Event_1930_1969_ID-1))
 
 print(LaNina_Events_1985_2024_soilwater_Yr0JJA(:LaNina_Total_Event_1985_2024_ID-1))
 print(LaNina_Events_1985_2024_soilwater_Yr1MAM(:LaNina_Total_Event_1985_2024_ID-1))
 print(LaNina_Events_1985_2024_soilwater_Yr1JJA(:LaNina_Total_Event_1985_2024_ID-1))
 print(LaNina_Events_1985_2024_soilwater_Yr1SON(:LaNina_Total_Event_1985_2024_ID-1))
 
 print(LaNina_Events_2030_2069_soilwater_Yr0JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1MAM(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1JJA(:LaNina_Total_Event_2030_2069_ID-1))
 print(LaNina_Events_2030_2069_soilwater_Yr1SON(:LaNina_Total_Event_2030_2069_ID-1))
 
end

