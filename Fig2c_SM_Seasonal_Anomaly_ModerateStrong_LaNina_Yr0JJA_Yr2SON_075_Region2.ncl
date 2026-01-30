;;;  This figure is used to diagnose why La Nina-induced droughts persist longer in Southwestern US
;;;  50 LENS2 ensemble members over 1851-2014
;;;  Created by Dr. Yelin Jiang at LDEO
;;;  June 24, 2025
;;;----------------------------------------------------------------------------------------------

begin
;;;Define Paths to the LENS2 ensemble data
;;;----------------------------------------------------------------------------------------------
  LENS2_ensemble_path = "/data2/yjiang/LENS2_derived_variables/"

;;;----------------------------------------------------------------------------------------------
;;;Load and read pre-processing data (ensemble mean)
;;;SST, Soil Moisture, ET, and Precipitation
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
;;;Region 2: Southwestern US
;;;----------------------------------------------------------------------------------------------
  lat_Subregion = ind(lat .ge. 26.5 .and. lat .le. 36)
  lon_Subregion = ind(lon .ge. 240 .and. lon .le. 261.5)

  ; Calculate the cosine of latitude values
  rad=4.0*atan(1.0)/180.0
  clat_CESM= cos(lat*rad)

  DryStart_Total_Event_ID = 0
  WetStart_Total_Event_ID = 0

  DryStart_Events_soilwater = new((/5000, 18/), "float")
  WetStart_Events_soilwater = new((/5000, 18/), "float")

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
   
 ; Calculate area-weighted average of Anomaly in soil moisture, precipitation, et, and p minus et
   soilwater_Zscore = (soilwater-soilwater_mean)/soilwater_std
   copy_VarCoords(soilwater,soilwater_Zscore)
   soilwater_Zscore_Subregion=wgt_areaave(soilwater_Zscore(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)

   soilwater_Anomaly = soilwater-soilwater_mean
   copy_VarCoords(soilwater,soilwater_Anomaly)
   soilwater_Anomaly_Subregion=wgt_areaave(soilwater_Anomaly(:,lat_Subregion,lon_Subregion),clat_CESM(lat_Subregion),1.0,0)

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
  soilwater_Anomaly_JAN=soilwater_Anomaly_Subregion(0::12)
  soilwater_Anomaly_FEB=soilwater_Anomaly_Subregion(1::12)
  soilwater_Anomaly_MAR=soilwater_Anomaly_Subregion(2::12)
  soilwater_Anomaly_APR=soilwater_Anomaly_Subregion(3::12)
  soilwater_Anomaly_MAY=soilwater_Anomaly_Subregion(4::12)
  soilwater_Anomaly_JUN=soilwater_Anomaly_Subregion(5::12)
  soilwater_Anomaly_JUL=soilwater_Anomaly_Subregion(6::12)
  soilwater_Anomaly_AUG=soilwater_Anomaly_Subregion(7::12)
  soilwater_Anomaly_SEP=soilwater_Anomaly_Subregion(8::12)
  soilwater_Anomaly_OCT=soilwater_Anomaly_Subregion(9::12)
  soilwater_Anomaly_NOV=soilwater_Anomaly_Subregion(10::12)
  soilwater_Anomaly_DEC=soilwater_Anomaly_Subregion(11::12)

  soilwater_Zscore_JJA=(soilwater_Zscore_JUN+soilwater_Zscore_JUL+soilwater_Zscore_AUG)/3.0
  DryStart_soilwater_Oneensemble = new((/200, 18/), "float")
  WetStart_soilwater_Oneensemble = new((/200, 18/), "float")

;;; the soil in the first summer is Dry  
   DryStart_k=0
    do i = 0, dimsizes(Nino34_runave_JAN) - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .le. -0.75) then

    DryStart_soilwater_Oneensemble(DryStart_k,0)=soilwater_Anomaly_JUN(i)
    DryStart_soilwater_Oneensemble(DryStart_k,1)=soilwater_Anomaly_JUL(i)
    DryStart_soilwater_Oneensemble(DryStart_k,2)=soilwater_Anomaly_AUG(i)
    DryStart_soilwater_Oneensemble(DryStart_k,3)=soilwater_Anomaly_SEP(i)
    DryStart_soilwater_Oneensemble(DryStart_k,4)=soilwater_Anomaly_OCT(i)
    DryStart_soilwater_Oneensemble(DryStart_k,5)=soilwater_Anomaly_NOV(i)
    DryStart_soilwater_Oneensemble(DryStart_k,6)=soilwater_Anomaly_DEC(i)
    DryStart_soilwater_Oneensemble(DryStart_k,7)=soilwater_Anomaly_JAN(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,8)=soilwater_Anomaly_FEB(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,9)=soilwater_Anomaly_MAR(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,10)=soilwater_Anomaly_APR(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,11)=soilwater_Anomaly_MAY(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,12)=soilwater_Anomaly_JUN(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,13)=soilwater_Anomaly_JUL(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,14)=soilwater_Anomaly_AUG(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,15)=soilwater_Anomaly_SEP(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,16)=soilwater_Anomaly_OCT(i+1)
    DryStart_soilwater_Oneensemble(DryStart_k,17)=soilwater_Anomaly_NOV(i+1)

    DryStart_k=DryStart_k+1
       end if
    end do


;;; the soil in the first summer is Wet 
   WetStart_k=0
    do i = 0, dimsizes(Nino34_runave_JAN) - 2
       if (Nino34_runave_DEC(i) .le. -1 .and. soilwater_Zscore_JJA(i) .gt. 0.75) then

    WetStart_soilwater_Oneensemble(WetStart_k,0)=soilwater_Anomaly_JUN(i)
    WetStart_soilwater_Oneensemble(WetStart_k,1)=soilwater_Anomaly_JUL(i)
    WetStart_soilwater_Oneensemble(WetStart_k,2)=soilwater_Anomaly_AUG(i)
    WetStart_soilwater_Oneensemble(WetStart_k,3)=soilwater_Anomaly_SEP(i)
    WetStart_soilwater_Oneensemble(WetStart_k,4)=soilwater_Anomaly_OCT(i)
    WetStart_soilwater_Oneensemble(WetStart_k,5)=soilwater_Anomaly_NOV(i)
    WetStart_soilwater_Oneensemble(WetStart_k,6)=soilwater_Anomaly_DEC(i)
    WetStart_soilwater_Oneensemble(WetStart_k,7)=soilwater_Anomaly_JAN(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,8)=soilwater_Anomaly_FEB(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,9)=soilwater_Anomaly_MAR(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,10)=soilwater_Anomaly_APR(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,11)=soilwater_Anomaly_MAY(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,12)=soilwater_Anomaly_JUN(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,13)=soilwater_Anomaly_JUL(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,14)=soilwater_Anomaly_AUG(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,15)=soilwater_Anomaly_SEP(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,16)=soilwater_Anomaly_OCT(i+1)
    WetStart_soilwater_Oneensemble(WetStart_k,17)=soilwater_Anomaly_NOV(i+1)

    WetStart_k=WetStart_k+1
       end if
    end do

  if DryStart_k .gt. 0 then
  DryStart_Events_soilwater(DryStart_Total_Event_ID:DryStart_Total_Event_ID+DryStart_k-1,:)=DryStart_soilwater_Oneensemble(:DryStart_k-1,:)
  delete(DryStart_soilwater_Oneensemble)
  DryStart_Total_Event_ID = DryStart_Total_Event_ID+DryStart_k
  end if

  if WetStart_k .gt. 0 then
  WetStart_Events_soilwater(WetStart_Total_Event_ID:WetStart_Total_Event_ID+WetStart_k-1,:)=WetStart_soilwater_Oneensemble(:WetStart_k-1,:)
  delete(WetStart_soilwater_Oneensemble)
  WetStart_Total_Event_ID = WetStart_Total_Event_ID+WetStart_k
  end if
end do


 DryStart_Events_soilwater_Yr1_JJA=dim_avg_n(DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,0:2),1)
 DryStart_Events_soilwater_Yr1_SON=dim_avg_n(DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,3:5),1)
 DryStart_Events_soilwater_Yr2_DJF=dim_avg_n(DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,6:8),1)
 DryStart_Events_soilwater_Yr2_MAM=dim_avg_n(DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,9:11),1)
 DryStart_Events_soilwater_Yr2_JJA=dim_avg_n(DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,12:14),1)
 DryStart_Events_soilwater_Yr2_SON=dim_avg_n(DryStart_Events_soilwater(:DryStart_Total_Event_ID-1,15:17),1)

 WetStart_Events_soilwater_Yr1_JJA=dim_avg_n(WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,0:2),1)
 WetStart_Events_soilwater_Yr1_SON=dim_avg_n(WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,3:5),1)
 WetStart_Events_soilwater_Yr2_DJF=dim_avg_n(WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,6:8),1)
 WetStart_Events_soilwater_Yr2_MAM=dim_avg_n(WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,9:11),1)
 WetStart_Events_soilwater_Yr2_JJA=dim_avg_n(WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,12:14),1)
 WetStart_Events_soilwater_Yr2_SON=dim_avg_n(WetStart_Events_soilwater(:WetStart_Total_Event_ID-1,15:17),1)

 qsort(DryStart_Events_soilwater_Yr1_JJA)
 DryStart_Events_soilwater_Yr1_JJA_25th=DryStart_Events_soilwater_Yr1_JJA(tointeger(DryStart_Total_Event_ID*0.25-1))
 DryStart_Events_soilwater_Yr1_JJA_75th=DryStart_Events_soilwater_Yr1_JJA(tointeger(DryStart_Total_Event_ID*0.75-1))
 qsort(DryStart_Events_soilwater_Yr1_SON)
 DryStart_Events_soilwater_Yr1_SON_25th=DryStart_Events_soilwater_Yr1_SON(tointeger(DryStart_Total_Event_ID*0.25-1))
 DryStart_Events_soilwater_Yr1_SON_75th=DryStart_Events_soilwater_Yr1_SON(tointeger(DryStart_Total_Event_ID*0.75-1))
 qsort(DryStart_Events_soilwater_Yr2_DJF)
 DryStart_Events_soilwater_Yr2_DJF_25th=DryStart_Events_soilwater_Yr2_DJF(tointeger(DryStart_Total_Event_ID*0.25-1))
 DryStart_Events_soilwater_Yr2_DJF_75th=DryStart_Events_soilwater_Yr2_DJF(tointeger(DryStart_Total_Event_ID*0.75-1))
 qsort(DryStart_Events_soilwater_Yr2_MAM)
 DryStart_Events_soilwater_Yr2_MAM_25th=DryStart_Events_soilwater_Yr2_MAM(tointeger(DryStart_Total_Event_ID*0.25-1))
 DryStart_Events_soilwater_Yr2_MAM_75th=DryStart_Events_soilwater_Yr2_MAM(tointeger(DryStart_Total_Event_ID*0.75-1))
 qsort(DryStart_Events_soilwater_Yr2_JJA)
 DryStart_Events_soilwater_Yr2_JJA_25th=DryStart_Events_soilwater_Yr2_JJA(tointeger(DryStart_Total_Event_ID*0.25-1))
 DryStart_Events_soilwater_Yr2_JJA_75th=DryStart_Events_soilwater_Yr2_JJA(tointeger(DryStart_Total_Event_ID*0.75-1))
 qsort(DryStart_Events_soilwater_Yr2_SON)
 DryStart_Events_soilwater_Yr2_SON_25th=DryStart_Events_soilwater_Yr2_SON(tointeger(DryStart_Total_Event_ID*0.25-1))
 DryStart_Events_soilwater_Yr2_SON_75th=DryStart_Events_soilwater_Yr2_SON(tointeger(DryStart_Total_Event_ID*0.75-1))

 qsort(WetStart_Events_soilwater_Yr1_JJA)
 WetStart_Events_soilwater_Yr1_JJA_25th=WetStart_Events_soilwater_Yr1_JJA(tointeger(WetStart_Total_Event_ID*0.25-1))
 WetStart_Events_soilwater_Yr1_JJA_75th=WetStart_Events_soilwater_Yr1_JJA(tointeger(WetStart_Total_Event_ID*0.75-1))
 qsort(WetStart_Events_soilwater_Yr1_SON)
 WetStart_Events_soilwater_Yr1_SON_25th=WetStart_Events_soilwater_Yr1_SON(tointeger(WetStart_Total_Event_ID*0.25-1))
 WetStart_Events_soilwater_Yr1_SON_75th=WetStart_Events_soilwater_Yr1_SON(tointeger(WetStart_Total_Event_ID*0.75-1))
 qsort(WetStart_Events_soilwater_Yr2_DJF)
 WetStart_Events_soilwater_Yr2_DJF_25th=WetStart_Events_soilwater_Yr2_DJF(tointeger(WetStart_Total_Event_ID*0.25-1))
 WetStart_Events_soilwater_Yr2_DJF_75th=WetStart_Events_soilwater_Yr2_DJF(tointeger(WetStart_Total_Event_ID*0.75-1))
 qsort(WetStart_Events_soilwater_Yr2_MAM)
 WetStart_Events_soilwater_Yr2_MAM_25th=WetStart_Events_soilwater_Yr2_MAM(tointeger(WetStart_Total_Event_ID*0.25-1))
 WetStart_Events_soilwater_Yr2_MAM_75th=WetStart_Events_soilwater_Yr2_MAM(tointeger(WetStart_Total_Event_ID*0.75-1))
 qsort(WetStart_Events_soilwater_Yr2_JJA)
 WetStart_Events_soilwater_Yr2_JJA_25th=WetStart_Events_soilwater_Yr2_JJA(tointeger(WetStart_Total_Event_ID*0.25-1))
 WetStart_Events_soilwater_Yr2_JJA_75th=WetStart_Events_soilwater_Yr2_JJA(tointeger(WetStart_Total_Event_ID*0.75-1))
 qsort(WetStart_Events_soilwater_Yr2_SON)
 WetStart_Events_soilwater_Yr2_SON_25th=WetStart_Events_soilwater_Yr2_SON(tointeger(WetStart_Total_Event_ID*0.25-1))
 WetStart_Events_soilwater_Yr2_SON_75th=WetStart_Events_soilwater_Yr2_SON(tointeger(WetStart_Total_Event_ID*0.75-1))

 DryStart_Events_soilwater_7months = new((/DryStart_Total_Event_ID, 6/), "float")
 DryStart_Events_soilwater_7months(:,0)=DryStart_Events_soilwater_Yr1_JJA
 DryStart_Events_soilwater_7months(:,1)=DryStart_Events_soilwater_Yr1_SON
 DryStart_Events_soilwater_7months(:,2)=DryStart_Events_soilwater_Yr2_DJF
 DryStart_Events_soilwater_7months(:,3)=DryStart_Events_soilwater_Yr2_MAM
 DryStart_Events_soilwater_7months(:,4)=DryStart_Events_soilwater_Yr2_JJA
 DryStart_Events_soilwater_7months(:,5)=DryStart_Events_soilwater_Yr2_SON
 DryStart_Events_soilwater_7months_avg=dim_avg_n(DryStart_Events_soilwater_7months,0)
 DryStart_Events_soilwater_7months_stddev=dim_stddev_n(DryStart_Events_soilwater_7months,0)

 DryStart_Events_soilwater_7months_25th = new(6, "float")
 DryStart_Events_soilwater_7months_25th(0)=DryStart_Events_soilwater_Yr1_JJA_25th
 DryStart_Events_soilwater_7months_25th(1)=DryStart_Events_soilwater_Yr1_SON_25th
 DryStart_Events_soilwater_7months_25th(2)=DryStart_Events_soilwater_Yr2_DJF_25th
 DryStart_Events_soilwater_7months_25th(3)=DryStart_Events_soilwater_Yr2_MAM_25th
 DryStart_Events_soilwater_7months_25th(4)=DryStart_Events_soilwater_Yr2_JJA_25th
 DryStart_Events_soilwater_7months_25th(5)=DryStart_Events_soilwater_Yr2_SON_25th
 DryStart_Events_soilwater_7months_75th = new(6, "float")
 DryStart_Events_soilwater_7months_75th(0)=DryStart_Events_soilwater_Yr1_JJA_75th
 DryStart_Events_soilwater_7months_75th(1)=DryStart_Events_soilwater_Yr1_SON_75th
 DryStart_Events_soilwater_7months_75th(2)=DryStart_Events_soilwater_Yr2_DJF_75th
 DryStart_Events_soilwater_7months_75th(3)=DryStart_Events_soilwater_Yr2_MAM_75th
 DryStart_Events_soilwater_7months_75th(4)=DryStart_Events_soilwater_Yr2_JJA_75th
 DryStart_Events_soilwater_7months_75th(5)=DryStart_Events_soilwater_Yr2_SON_75th

 WetStart_Events_soilwater_7months = new((/WetStart_Total_Event_ID, 6/), "float")
 WetStart_Events_soilwater_7months(:,0)=WetStart_Events_soilwater_Yr1_JJA
 WetStart_Events_soilwater_7months(:,1)=WetStart_Events_soilwater_Yr1_SON
 WetStart_Events_soilwater_7months(:,2)=WetStart_Events_soilwater_Yr2_DJF
 WetStart_Events_soilwater_7months(:,3)=WetStart_Events_soilwater_Yr2_MAM
 WetStart_Events_soilwater_7months(:,4)=WetStart_Events_soilwater_Yr2_JJA
 WetStart_Events_soilwater_7months(:,5)=WetStart_Events_soilwater_Yr2_SON
 WetStart_Events_soilwater_7months_avg=dim_avg_n(WetStart_Events_soilwater_7months,0)
 WetStart_Events_soilwater_7months_stddev=dim_stddev_n(WetStart_Events_soilwater_7months,0)

 WetStart_Events_soilwater_7months_25th = new(6, "float")
 WetStart_Events_soilwater_7months_25th(0)=WetStart_Events_soilwater_Yr1_JJA_25th
 WetStart_Events_soilwater_7months_25th(1)=WetStart_Events_soilwater_Yr1_SON_25th
 WetStart_Events_soilwater_7months_25th(2)=WetStart_Events_soilwater_Yr2_DJF_25th
 WetStart_Events_soilwater_7months_25th(3)=WetStart_Events_soilwater_Yr2_MAM_25th
 WetStart_Events_soilwater_7months_25th(4)=WetStart_Events_soilwater_Yr2_JJA_25th
 WetStart_Events_soilwater_7months_25th(5)=WetStart_Events_soilwater_Yr2_SON_25th
 WetStart_Events_soilwater_7months_75th = new(6, "float")
 WetStart_Events_soilwater_7months_75th(0)=WetStart_Events_soilwater_Yr1_JJA_75th
 WetStart_Events_soilwater_7months_75th(1)=WetStart_Events_soilwater_Yr1_SON_75th
 WetStart_Events_soilwater_7months_75th(2)=WetStart_Events_soilwater_Yr2_DJF_75th
 WetStart_Events_soilwater_7months_75th(3)=WetStart_Events_soilwater_Yr2_MAM_75th
 WetStart_Events_soilwater_7months_75th(4)=WetStart_Events_soilwater_Yr2_JJA_75th
 WetStart_Events_soilwater_7months_75th(5)=WetStart_Events_soilwater_Yr2_SON_75th

 wks_type = "newpdf"
 wks_type@wkBackgroundOpacityF = 0.0
wks = gsn_open_wks(wks_type, "Fig2c_SM_Seasonal_Anomaly_ModerateStrong_LaNina_Yr0JJA_Yr2SON_075_Region2")
  res                        = True
  res@gsnDraw  = False
  res@gsnFrame = False
  res@xyLineThicknesses = (/2,2/)
  res@xyLineColors      = (/"chocolate4","springgreen4"/)
  res@xyDashPatterns    = (/0,0/) ; solid lines

  res@gsnMaximize = True
  res@tmYUseLeft           = False   ; Make right axis independent of left
  res@tmYLOn               = True   ; Turn on left tickmarks
  res@tmYROn               = False    ; Turn off right tickmarks
  res@tmXTOn               = False   ; Turn off top tickmarks
  res@tmYLLabelsOn         = True   ; Turn on left labels
  res@tmYRLabelsOn         = False    ; Turn off right labels
  res@tmYRMinorOn          = False   ; Turn off minor ticks on Y axis
  ;res@tmYRLabelFontHeightF = 0.01   ; Increase font height
  res@tmYLMinorOn               = False
  res@gsnDraw =False
  res@gsnFrame=False

  res@gsnYRefLine=0
  res@gsnYRefLineDashPattern=0
  res@tmYLMajorLengthF        = 0.05
  res@tmXBMajorLengthF        = 0.05

  res@trXMinF        = -0.25  ; set minimum X-axis value
  res@trXMaxF        = 5.25  ; set maximum X-axis value

  time_DryStart=ispan(0,5,1)-0.125
  time_WetStart=ispan(0,5,1)+0.125

  res@tmXBMode="Explicit"
  res@tmXBValues=(/0,1,2,3,4,5/)
  res@tmXBLabels=(/"Yr0 JJA","Yr0 SON","Yr1 DJF","Yr1 MAM","Yr1 JJA","Yr1 SON"/)

 res@tmBorderThicknessF = 2.5;10.0

  res@vpHeightF=2.4
  res@vpWidthF= 6;7.2;4.8
  res@trYMaxF         =  55
  res@trYMinF         = -55

  res@gsnYRefLine = 0
  res@gsnYRefLineDashPattern = 11
  res@gsnYRefLineThicknessF = 2
  res@gsnYRefLineColor = "black"

  plot = gsn_csm_xy(wks,(/time_DryStart,time_WetStart/),(/DryStart_Events_soilwater_7months_avg,WetStart_Events_soilwater_7months_avg/), res)

  ebres = True
  ebres@gsLineThicknessF = 3.0
  DryStart_centers   = new(dimsizes(DryStart_Events_soilwater_7months_avg),graphic)
  WetStart_centers   = new(dimsizes(WetStart_Events_soilwater_7months_avg),graphic)
  DryStart_error_bar   = new(dimsizes(DryStart_Events_soilwater_7months_avg),graphic)
  WetStart_error_bar   = new(dimsizes(WetStart_Events_soilwater_7months_avg),graphic)

print(WetStart_Events_soilwater_7months_avg)
print(DryStart_Events_soilwater_7months_avg)
 
do i = 0, 5
  ebres@gsMarkerIndex         = 16
  ebres@gsMarkerSizeF         = 0.0175;05
  ebres@gsMarkerColor         = "chocolate4"
  DryStart_centers(i)   = gsn_add_polymarker(wks,plot,i-0.125,DryStart_Events_soilwater_7months_avg(i),ebres)
  ebres@gsMarkerColor         = "springgreen4"
  WetStart_centers(i)   = gsn_add_polymarker(wks,plot,i+0.125,WetStart_Events_soilwater_7months_avg(i),ebres)

 ebres@gsLineThicknessF = 4.0
 ebres@gsLineColor = "chocolate4"
 DryStart_error_bar(i) = gsn_add_polyline(wks,plot,(/i-0.125,i-0.125/),(/DryStart_Events_soilwater_7months_75th(i),DryStart_Events_soilwater_7months_25th(i)/),ebres)
 ebres@gsLineColor = "springgreen4"
 WetStart_error_bar(i) = gsn_add_polyline(wks,plot,(/i+0.125,i+0.125/),(/WetStart_Events_soilwater_7months_75th(i),WetStart_Events_soilwater_7months_25th(i)/),ebres)
end do

draw(plot)
frame(wks)

end

