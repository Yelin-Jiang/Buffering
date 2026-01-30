;;;  This figure is used to plot the impact of soil moisture preceding moderate&strong LaNinas
;;;  Droughts in the following year
;;;  50 LENS2 ensemble members over 1851-2014
;;;  Created by Dr. Yelin Jiang at LDEO
;;;  June 23, 2025
;;;----------------------------------------------------------------------------------------------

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
  SST_mean = f_SST_mean[:]->SST(:1979,:,:) ;1850-2014
  soilwater_mean = f_soilwater_mean[:]->SOILWATER_200CM(:1979,:,:)
  soilwater_std  =  f_soilwater_std[:]->SOILWATER_200CM(:1979,:,:)
  soilwater_std=where(soilwater_std.eq.0,soilwater_std@_FillValue,soilwater_std)

;;;----------------------------------------------------------------------------------------------
;;;Extract geographical information of CESM at f09 spatial resolution
;;;----------------------------------------------------------------------------------------------
  lat = f_SST_mean[:]->lat
  lon = f_SST_mean[:]->lon 
  ; Find the indices for Nino3.4 (5N-5S, 170W-120W) (190°–240° for 170°W–120°W in 0-360 system)
  lat_Nino34 = ind(lat .ge. -5 .and. lat .le. 5)
  lon_Nino34 = ind(lon .ge. 190 .and. lon .le. 240)
;;;----------------------------------------------------------------------------------------------
;;;Sub-region 1
;;;----------------------------------------------------------------------------------------------
  lat_Subregion = ind(lat .ge. 34.5 .and. lat .le. 42)
  lon_Subregion = ind(lon .ge. 235.5 .and. lon .le. 240)

  ; Calculate the cosine of latitude values
  rad=4.0*atan(1.0)/180.0
  clat_CESM= cos(lat*rad)

  DryStart_Total_Event_ID = 0
  Neutral_Total_Event_ID = 0
  WetStart_Total_Event_ID = 0
  DryStart_Events_soilwater = new((/5000, 18/), "float")
   Neutral_Events_soilwater = new((/5000, 18/), "float")
  WetStart_Events_soilwater = new((/5000, 18/), "float")
       All_Events_soilwater = new((/5000, 18/), "float")

  n_members = 50
do member =1 , n_members
  member_id = tostring_with_format(member, "%.3d")
  print("----------------------------------------------------------------------------------------------")
  print("Processing ensemble member: "+member_id)
  print("----------------------------------------------------------------------------------------------")

  ; Load data for the current ensemble member
  LENS2_SOILWATER     = addfiles(LENS2_ensemble_path + "/SOILWATER_200CM/b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  LENS2_SST           = addfiles(LENS2_ensemble_path + "/SST/b.e21.f09_g17.LE2-" + member_id + ".cam.h0.SST.185001-210012.nc", "r")
  soilwater=LENS2_SOILWATER[:]->SOILWATER_200CM(:1979,:,:); soil moisture data from January 1850 to December 2014
  SST=LENS2_SST[:]->SST(:1979,:,:)

   ; Calculate SST anomalies and Niño 3.4 index
   SST_anomaly = SST - SST_mean
   copy_VarCoords(SST,SST_anomaly)
   Nino34= dim_avg_n_Wrap(SST_anomaly(:,lat_Nino34,lon_Nino34), (/1,2/))
   Nino34_runave=runave_n_Wrap(Nino34,3,0,0)
   
 ; Calculate area-weighted average of Z-socres in soil moisture and precipitation
   soilwater_Zscore = (soilwater-soilwater_mean)/soilwater_std
   copy_VarCoords(soilwater,soilwater_Zscore)
   soilwater_Zscore_Subregion=wgt_areaave(soilwater_Zscore(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)

  Nino34_runave_JAN=Nino34_runave(0::12)
  Nino34_runave_FEB=Nino34_runave(1::12)
  Nino34_runave_MAR=Nino34_runave(2::12)
  Nino34_runave_APR=Nino34_runave(3::12)
  Nino34_runave_MAY=Nino34_runave(4::12)
  Nino34_runave_JUN=Nino34_runave(5::12)
  Nino34_runave_JUL=Nino34_runave(6::12)
  Nino34_runave_AUG=Nino34_runave(7::12)
  Nino34_runave_SEP=Nino34_runave(8::12)
  Nino34_runave_OCT=Nino34_runave(9::12)
  Nino34_runave_NOV=Nino34_runave(10::12)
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

  soilwater_Zscore_JJA=(soilwater_Zscore_JUN+soilwater_Zscore_JUL+soilwater_Zscore_AUG)/3.0
  DryStart_soilwater_Oneensemble = new((/200, 18/), "float")
   Neutral_soilwater_Oneensemble = new((/200, 18/), "float")
  WetStart_soilwater_Oneensemble = new((/200, 18/), "float")

;;; the soil in the first summer is Dry  
   DryStart_k=0
    do i = 0, dimsizes(Nino34_runave_JAN) - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .le. -0.75) then
    DryStart_soilwater_Oneensemble(DryStart_k,0)=soilwater_Zscore_JUN(i)
    DryStart_soilwater_Oneensemble(DryStart_k,1)=soilwater_Zscore_JUL(i)
    DryStart_soilwater_Oneensemble(DryStart_k,2)=soilwater_Zscore_AUG(i)
    DryStart_soilwater_Oneensemble(DryStart_k,3)=soilwater_Zscore_SEP(i)
    DryStart_soilwater_Oneensemble(DryStart_k,4)=soilwater_Zscore_OCT(i)
    DryStart_soilwater_Oneensemble(DryStart_k,5)=soilwater_Zscore_NOV(i)
    DryStart_soilwater_Oneensemble(DryStart_k,6)=soilwater_Zscore_DEC(i)
    DryStart_soilwater_Oneensemble(DryStart_k,7)=soilwater_Zscore_JAN(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,8)=soilwater_Zscore_FEB(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,9)=soilwater_Zscore_MAR(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,10)=soilwater_Zscore_APR(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,11)=soilwater_Zscore_MAY(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,12)=soilwater_Zscore_JUN(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,13)=soilwater_Zscore_JUL(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,14)=soilwater_Zscore_AUG(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,15)=soilwater_Zscore_SEP(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,16)=soilwater_Zscore_OCT(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,17)=soilwater_Zscore_NOV(i+1)
    DryStart_k=DryStart_k+1
       end if
    end do

;;; the soil in the first summer is Neutral 
   Neutral_k=0
    do i = 0, dimsizes(Nino34_runave_JAN) - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .le. 0.75 .and. soilwater_Zscore_JJA(i) .gt. -0.75) then
    Neutral_soilwater_Oneensemble(Neutral_k,0)=soilwater_Zscore_JUN(i)
    Neutral_soilwater_Oneensemble(Neutral_k,1)=soilwater_Zscore_JUL(i)
    Neutral_soilwater_Oneensemble(Neutral_k,2)=soilwater_Zscore_AUG(i)
    Neutral_soilwater_Oneensemble(Neutral_k,3)=soilwater_Zscore_SEP(i)
    Neutral_soilwater_Oneensemble(Neutral_k,4)=soilwater_Zscore_OCT(i)
    Neutral_soilwater_Oneensemble(Neutral_k,5)=soilwater_Zscore_NOV(i)
    Neutral_soilwater_Oneensemble(Neutral_k,6)=soilwater_Zscore_DEC(i)
    Neutral_soilwater_Oneensemble(Neutral_k,7)=soilwater_Zscore_JAN(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,8)=soilwater_Zscore_FEB(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,9)=soilwater_Zscore_MAR(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,10)=soilwater_Zscore_APR(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,11)=soilwater_Zscore_MAY(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,12)=soilwater_Zscore_JUN(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,13)=soilwater_Zscore_JUL(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,14)=soilwater_Zscore_AUG(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,15)=soilwater_Zscore_SEP(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,16)=soilwater_Zscore_OCT(i+1)
    Neutral_soilwater_Oneensemble(Neutral_k,17)=soilwater_Zscore_NOV(i+1)
    Neutral_k=Neutral_k+1
       end if
    end do

;;; the soil in the first summer is Wet 
   WetStart_k=0
    do i = 0, dimsizes(Nino34_runave_JAN) - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .gt. 0.75) then
    WetStart_soilwater_Oneensemble(WetStart_k,0)=soilwater_Zscore_JUN(i)
    WetStart_soilwater_Oneensemble(WetStart_k,1)=soilwater_Zscore_JUL(i)
    WetStart_soilwater_Oneensemble(WetStart_k,2)=soilwater_Zscore_AUG(i)
    WetStart_soilwater_Oneensemble(WetStart_k,3)=soilwater_Zscore_SEP(i)
    WetStart_soilwater_Oneensemble(WetStart_k,4)=soilwater_Zscore_OCT(i)
    WetStart_soilwater_Oneensemble(WetStart_k,5)=soilwater_Zscore_NOV(i)
    WetStart_soilwater_Oneensemble(WetStart_k,6)=soilwater_Zscore_DEC(i)
    WetStart_soilwater_Oneensemble(WetStart_k,7)=soilwater_Zscore_JAN(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,8)=soilwater_Zscore_FEB(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,9)=soilwater_Zscore_MAR(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,10)=soilwater_Zscore_APR(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,11)=soilwater_Zscore_MAY(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,12)=soilwater_Zscore_JUN(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,13)=soilwater_Zscore_JUL(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,14)=soilwater_Zscore_AUG(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,15)=soilwater_Zscore_SEP(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,16)=soilwater_Zscore_OCT(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,17)=soilwater_Zscore_NOV(i+1)
    WetStart_k=WetStart_k+1
       end if
    end do

  if DryStart_k .gt. 0 then
  DryStart_Events_soilwater(DryStart_Total_Event_ID:DryStart_Total_Event_ID+DryStart_k-1,:)=DryStart_soilwater_Oneensemble(:DryStart_k-1,:)
  delete(DryStart_soilwater_Oneensemble)
  DryStart_Total_Event_ID = DryStart_Total_Event_ID+DryStart_k
  end if

  if Neutral_k .gt. 0 then
  Neutral_Events_soilwater(Neutral_Total_Event_ID:Neutral_Total_Event_ID+Neutral_k-1,:)=Neutral_soilwater_Oneensemble(:Neutral_k-1,:)
  delete(Neutral_soilwater_Oneensemble)
  Neutral_Total_Event_ID = Neutral_Total_Event_ID+Neutral_k
  end if

  if WetStart_k .gt. 0 then
  WetStart_Events_soilwater(WetStart_Total_Event_ID:WetStart_Total_Event_ID+WetStart_k-1,:)=WetStart_soilwater_Oneensemble(:WetStart_k-1,:)
  delete(WetStart_soilwater_Oneensemble)
  WetStart_Total_Event_ID = WetStart_Total_Event_ID+WetStart_k
  end if
end do

print(DryStart_Total_Event_ID)
print(Neutral_Total_Event_ID)
print(WetStart_Total_Event_ID)

 All_Events_soilwater(:DryStart_Total_Event_ID-1,:)=DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,:)
 All_Events_soilwater(DryStart_Total_Event_ID:DryStart_Total_Event_ID+Neutral_Total_Event_ID-1,:)=Neutral_Events_soilwater(:Neutral_Total_Event_ID-1,:)
 All_Events_soilwater(DryStart_Total_Event_ID+Neutral_Total_Event_ID:DryStart_Total_Event_ID+Neutral_Total_Event_ID+WetStart_Total_Event_ID-1,:)=WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,:)

 DryStart_Ensemble_mean_soilwater=dim_avg_n(DryStart_Events_soilwater,0)
 WetStart_Ensemble_mean_soilwater=dim_avg_n(WetStart_Events_soilwater,0)
 Neutral_Ensemble_mean_soilwater=dim_avg_n(Neutral_Events_soilwater,0)
 All_Events_mean_soilwater=dim_avg_n(All_Events_soilwater,0)

 DryStart_Events_soilwater_Yr1_JJA=dim_avg_n(DryStart_Events_soilwater(:,0:2),1)
 DryStart_Events_soilwater_Yr1_SON=dim_avg_n(DryStart_Events_soilwater(:,3:5),1)
 DryStart_Events_soilwater_Yr2_DJF=dim_avg_n(DryStart_Events_soilwater(:,6:8),1)
 DryStart_Events_soilwater_Yr2_MAM=dim_avg_n(DryStart_Events_soilwater(:,9:11),1)
 DryStart_Events_soilwater_Yr2_JJA=dim_avg_n(DryStart_Events_soilwater(:,12:14),1)
 DryStart_Events_soilwater_Yr2_SON=dim_avg_n(DryStart_Events_soilwater(:,15:17),1)

 Neutral_Events_soilwater_Yr1_JJA=dim_avg_n(Neutral_Events_soilwater(:,0:2),1)
 Neutral_Events_soilwater_Yr1_SON=dim_avg_n(Neutral_Events_soilwater(:,3:5),1)
 Neutral_Events_soilwater_Yr2_DJF=dim_avg_n(Neutral_Events_soilwater(:,6:8),1)
 Neutral_Events_soilwater_Yr2_MAM=dim_avg_n(Neutral_Events_soilwater(:,9:11),1)
 Neutral_Events_soilwater_Yr2_JJA=dim_avg_n(Neutral_Events_soilwater(:,12:14),1)
 Neutral_Events_soilwater_Yr2_SON=dim_avg_n(Neutral_Events_soilwater(:,15:17),1)

 WetStart_Events_soilwater_Yr1_JJA=dim_avg_n(WetStart_Events_soilwater(:,0:2),1)
 WetStart_Events_soilwater_Yr1_SON=dim_avg_n(WetStart_Events_soilwater(:,3:5),1)
 WetStart_Events_soilwater_Yr2_DJF=dim_avg_n(WetStart_Events_soilwater(:,6:8),1)
 WetStart_Events_soilwater_Yr2_MAM=dim_avg_n(WetStart_Events_soilwater(:,9:11),1)
 WetStart_Events_soilwater_Yr2_JJA=dim_avg_n(WetStart_Events_soilwater(:,12:14),1)
 WetStart_Events_soilwater_Yr2_SON=dim_avg_n(WetStart_Events_soilwater(:,15:17),1)

 All_Events_soilwater_Yr1_JJA=avg(All_Events_soilwater(:,0:2))
 All_Events_soilwater_Yr1_SON=avg(All_Events_soilwater(:,3:5))
 All_Events_soilwater_Yr2_DJF=avg(All_Events_soilwater(:,6:8))
 All_Events_soilwater_Yr2_MAM=avg(All_Events_soilwater(:,9:11))
 All_Events_soilwater_Yr2_JJA=avg(All_Events_soilwater(:,12:14))
 All_Events_soilwater_Yr2_SON=avg(All_Events_soilwater(:,15:17))

print(DryStart_Events_soilwater_Yr1_JJA(:DryStart_Total_Event_ID-1))
print(DryStart_Events_soilwater_Yr1_SON(:DryStart_Total_Event_ID-1))
print(DryStart_Events_soilwater_Yr2_DJF(:DryStart_Total_Event_ID-1))
print(DryStart_Events_soilwater_Yr2_MAM(:DryStart_Total_Event_ID-1))
print(DryStart_Events_soilwater_Yr2_JJA(:DryStart_Total_Event_ID-1))
print(DryStart_Events_soilwater_Yr2_SON(:DryStart_Total_Event_ID-1))

print(WetStart_Events_soilwater_Yr1_JJA(:WetStart_Total_Event_ID-1))
print(WetStart_Events_soilwater_Yr1_SON(:WetStart_Total_Event_ID-1))
print(WetStart_Events_soilwater_Yr2_DJF(:WetStart_Total_Event_ID-1))
print(WetStart_Events_soilwater_Yr2_MAM(:WetStart_Total_Event_ID-1))
print(WetStart_Events_soilwater_Yr2_JJA(:WetStart_Total_Event_ID-1))
print(WetStart_Events_soilwater_Yr2_SON(:WetStart_Total_Event_ID-1))

print(All_Events_soilwater_Yr1_JJA)
print(All_Events_soilwater_Yr1_SON)
print(All_Events_soilwater_Yr2_DJF)
print(All_Events_soilwater_Yr2_MAM)
print(All_Events_soilwater_Yr2_JJA)
print(All_Events_soilwater_Yr2_SON)

p_Yr1_JJA=kolsm2_n(DryStart_Events_soilwater_Yr1_JJA(:DryStart_Total_Event_ID-1),WetStart_Events_soilwater_Yr1_JJA(:WetStart_Total_Event_ID-1),-1)
print(p_Yr1_JJA)
p_Yr1_SON=kolsm2_n(DryStart_Events_soilwater_Yr1_SON(:DryStart_Total_Event_ID-1),WetStart_Events_soilwater_Yr1_SON(:WetStart_Total_Event_ID-1),-1)
print(p_Yr1_SON)
p_Yr2_DJF=kolsm2_n(DryStart_Events_soilwater_Yr2_DJF(:DryStart_Total_Event_ID-1),WetStart_Events_soilwater_Yr2_DJF(:WetStart_Total_Event_ID-1),-1)
print(p_Yr2_DJF)
p_Yr2_MAM=kolsm2_n(DryStart_Events_soilwater_Yr2_MAM(:DryStart_Total_Event_ID-1),WetStart_Events_soilwater_Yr2_MAM(:WetStart_Total_Event_ID-1),-1)
print(p_Yr2_MAM)
p_Yr2_JJA=kolsm2_n(DryStart_Events_soilwater_Yr2_JJA(:DryStart_Total_Event_ID-1),WetStart_Events_soilwater_Yr2_JJA(:WetStart_Total_Event_ID-1),-1)
print(p_Yr2_JJA)
p_Yr2_SON=kolsm2_n(DryStart_Events_soilwater_Yr2_SON(:DryStart_Total_Event_ID-1),WetStart_Events_soilwater_Yr2_SON(:WetStart_Total_Event_ID-1),-1)
print(p_Yr2_SON)

end

