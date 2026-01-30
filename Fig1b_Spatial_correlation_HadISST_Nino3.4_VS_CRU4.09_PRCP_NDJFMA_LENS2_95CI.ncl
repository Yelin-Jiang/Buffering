;;;  This NCL script is used to check how tropical Pacific SST influence precipitation over the CONUS
;;;  50 LENS2 ensemble members over 1985-2024
;;;  Created by Dr. Yelin Jiang at Lamont
;;;  June 22, 2025
;;;----------------------------------------------------------------------------------------------
;;;----------------------------------------------------------------------------------------------
;;;----------------------------------------------------------------------------------------------

begin

  f_HadISST = addfiles("/data1/yjiang/Observations/HadISST_sst.nc","r")
  HadISST=f_HadISST[:]->sst(1368:1859,:,:);1984-2024 
  lat_HadISST=f_HadISST[:]->latitude
  lon_HadISST=f_HadISST[:]->longitude
  ;printVarSummary(HadISST)

  f_CRU_PRE = addfiles("/data1/yjiang/Observations/CRU/CRU4.09/cru_ts4.09.1901.2024.pre.dat.nc","r")
  lat_CRU=f_CRU_PRE[:]->lat
  lon_CRU=f_CRU_PRE[:]->lon
  lon_CRU=where(lon_CRU.lt.0,lon_CRU+360,lon_CRU)
  CRU_PRE = f_CRU_PRE[:]->pre(996:,:,:);1984-2024
  printVarSummary(CRU_PRE)

  ; Find the indices for Nino3.4 (5N-5S, 170W-120W) (190°–240° for 170°W–120°W in 0-360 system)
  lat_Nino34_HadISST = ind(lat_HadISST .ge. -5 .and. lat_HadISST .le. 5)
  lon_Nino34_HadISST = ind(lon_HadISST .ge. -170 .and. lon_HadISST .le. -120)
  ; Subset the data for subregions and calculate the spatial averages
  sst_Nino34_HadISST_monthly  = dim_avg_n_Wrap(HadISST(:,lat_Nino34_HadISST,lon_Nino34_HadISST),(/1,2/))

  SST_Nino34_HadISST_JAN=sst_Nino34_HadISST_monthly(12:491:12);1985-2024
  SST_Nino34_HadISST_FEB=sst_Nino34_HadISST_monthly(13:491:12);1985-2024
  SST_Nino34_HadISST_MAR=sst_Nino34_HadISST_monthly(14:491:12);1985-2024
  SST_Nino34_HadISST_APR=sst_Nino34_HadISST_monthly(15:491:12);1985-2024
  SST_Nino34_HadISST_NOV=sst_Nino34_HadISST_monthly(10:479:12);1984-2023
  SST_Nino34_HadISST_DEC=sst_Nino34_HadISST_monthly(11:479:12);1984-2023
  SST_Nino34_HadISST_NDJFMA=(SST_Nino34_HadISST_JAN+SST_Nino34_HadISST_FEB+SST_Nino34_HadISST_MAR+SST_Nino34_HadISST_APR+SST_Nino34_HadISST_NOV+SST_Nino34_HadISST_DEC)/6.0

  CRU_PRE_JAN=CRU_PRE(12:491:12,:,:);1985-2024
  CRU_PRE_FEB=CRU_PRE(13:491:12,:,:);1985-2024
  CRU_PRE_MAR=CRU_PRE(14:491:12,:,:);1985-2024
  CRU_PRE_APR=CRU_PRE(15:491:12,:,:);1985-2024
  CRU_PRE_NOV=CRU_PRE(10:479:12,:,:);1984-2023
  CRU_PRE_DEC=CRU_PRE(11:479:12,:,:);1984-2023

  CRU_PRE_NDJFMA=(CRU_PRE_JAN+CRU_PRE_FEB+CRU_PRE_MAR+CRU_PRE_APR+CRU_PRE_NOV+CRU_PRE_DEC)/6.0
  copy_VarCoords(CRU_PRE_JAN,CRU_PRE_NDJFMA)
  ;printVarSummary(CRU_PRE_NDJFMA)
  ;;;;;;;; detrend SST and precipitation
  ;SST_Nino34_HadISST_NDJFMA_dtrend=dtrend(SST_Nino34_HadISST_NDJFMA,False)
  ;CRU_PRE_NDJFMA_dtrend=dtrend_n(CRU_PRE_NDJFMA,False,0)
  corr_Nino34_HadISST_PRE_NDJFMA=escorc_n(CRU_PRE_NDJFMA(:,:,:),SST_Nino34_HadISST_NDJFMA(:),0,0)

;;;===================================================================================================
;;;===================================================================================================
;;;===================================================================================================
  LENS2_ensemble_path_rain = "/data2/yjiang/derived_variables/RAIN/"
  LENS2_ensemble_path_snow = "/data2/yjiang/derived_variables/SNOW/"
  LENS2_ensemble_path_sst = "/data2/yjiang/derived_variables/SST/"

  corr_50member_Nino34_PRE_NDJFMA=new((/50,192,288/),"float")

  f1 = addfiles(LENS2_ensemble_path_sst + "b.e21.f09_g17.LE2-001.cam.h0.SST.185001-210012.nc", "r")
  lat = f1[:]->lat
  lon = f1[:]->lon
  SST_001 = f1[:]->SST
  copy_VarCoords(SST_001(:49,:,:),corr_50member_Nino34_PRE_NDJFMA)

  ; Find the indices for Nino3.4 (5N-5S, 170W-120W) (190°–240° for 170°W–120°W in 0-360 system)
  lat_Nino34 = ind(lat .ge. -5 .and. lat .le. 5)
  lon_Nino34 = ind(lon .ge. 190 .and. lon .le. 240)
;;;---------------------------------------------------------------------------
;;;---------------------------------------------------------------------------
;;;---------------------------------------------------------------------------
  print("Do loop for calculating ")

  n_members = 50
  do member =1 , n_members
  member_id = tostring_with_format(member, "%.3d")
  print("Processing ensemble member: "+member_id)
  LENS2_RAIN = addfiles(LENS2_ensemble_path_rain + "b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.RAIN.185001-210012.nc", "r")
  LENS2_SNOW = addfiles(LENS2_ensemble_path_snow + "b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.SNOW.185001-210012.nc", "r")
  LENS2_SST  = addfiles(LENS2_ensemble_path_sst  + "b.e21.f09_g17.LE2-" + member_id + ".cam.h0.SST.185001-210012.nc", "r")

  rain=LENS2_RAIN[:]->RAIN(1608:2099,:,:);1984-2024
  snow=LENS2_SNOW[:]->SNOW(1608:2099,:,:);1984-2024 
     sst=LENS2_SST[:]->SST(1608:2099,:,:);1984-2024
  precipitation=(rain+snow)*3600*24
  copy_VarCoords(rain, precipitation)

  ; Subset the data for subregions and calculate the spatial averages
  sst_Nino34_monthly  = dim_avg_n_Wrap(sst(:, lat_Nino34,lon_Nino34),(/1,2/))
  printVarSummary(sst_Nino34_monthly)

  sst_Nino34_monthly_JAN=sst_Nino34_monthly(12:491:12);1985-2024
  sst_Nino34_monthly_FEB=sst_Nino34_monthly(13:491:12);1985-2024
  sst_Nino34_monthly_MAR=sst_Nino34_monthly(14:491:12);1985-2024
  sst_Nino34_monthly_APR=sst_Nino34_monthly(15:491:12);1985-2024
  sst_Nino34_monthly_NOV=sst_Nino34_monthly(10:479:12);1984-2023
  sst_Nino34_monthly_DEC=sst_Nino34_monthly(11:479:12);1984-2023
  SST_Nino34_members_NDJFMA=(sst_Nino34_monthly_JAN+sst_Nino34_monthly_FEB+sst_Nino34_monthly_MAR+sst_Nino34_monthly_APR+sst_Nino34_monthly_NOV+sst_Nino34_monthly_DEC)/6.0

  precipitation_JAN=precipitation(12:491:12,:,:);1985-2024
  precipitation_FEB=precipitation(13:491:12,:,:);1985-2024
  precipitation_MAR=precipitation(14:491:12,:,:);1985-2024
  precipitation_APR=precipitation(15:491:12,:,:);1985-2024
  precipitation_NOV=precipitation(10:479:12,:,:);1984-2023
  precipitation_DEC=precipitation(11:479:12,:,:);1984-2023
  PRE_members_NDJFMA=(precipitation_JAN+precipitation_FEB+precipitation_MAR+precipitation_APR+precipitation_NOV+precipitation_DEC)/6.0
  copy_VarCoords(precipitation(:39,:,:),PRE_members_NDJFMA)

  ;;;derive the correlation between SST and precipitation and between SST and soil moisture
  corr_Nino34_PRE_NDJFMA=escorc_n(PRE_members_NDJFMA(:,:,:),SST_Nino34_members_NDJFMA(:),0,0)
  copy_VarCoords(precipitation(0,:,:),corr_Nino34_PRE_NDJFMA)
  corr_50member_Nino34_PRE_NDJFMA(member-1,:,:)=corr_Nino34_PRE_NDJFMA
  end do

 avg_corr_Nino34_PRE_NDJFMA=dim_avg_n_Wrap(corr_50member_Nino34_PRE_NDJFMA,(/0/))
 copy_VarCoords(corr_50member_Nino34_PRE_NDJFMA(0,:,:),avg_corr_Nino34_PRE_NDJFMA)
 stddev_corr_Nino34_PRE_NDJFMA=dim_stddev_n_Wrap(corr_50member_Nino34_PRE_NDJFMA,(/0/))
 copy_VarCoords(corr_50member_Nino34_PRE_NDJFMA(0,:,:),stddev_corr_Nino34_PRE_NDJFMA)
 upper_corr_Nino34_PRE_NDJFMA=avg_corr_Nino34_PRE_NDJFMA+1.96*stddev_corr_Nino34_PRE_NDJFMA
 lower_corr_Nino34_PRE_NDJFMA=avg_corr_Nino34_PRE_NDJFMA-1.96*stddev_corr_Nino34_PRE_NDJFMA
 copy_VarCoords(SST_001(0,:,:),upper_corr_Nino34_PRE_NDJFMA)
 copy_VarCoords(SST_001(0,:,:),lower_corr_Nino34_PRE_NDJFMA)

  opt = True
  opt@critpc = 25 
  corr_Nino34_HadISST_PRE_NDJFMA_CESM=area_hi2lores_Wrap(lon_CRU,lat_CRU,corr_Nino34_HadISST_PRE_NDJFMA,False,1,lon,lat,opt)
  printMinMax(corr_Nino34_HadISST_PRE_NDJFMA,0)
  printMinMax(corr_Nino34_HadISST_PRE_NDJFMA_CESM,0)
  printVarSummary(corr_Nino34_HadISST_PRE_NDJFMA_CESM)

  corr_Nino34_HadISST_PRE_NDJFMA_stippling=where(corr_Nino34_HadISST_PRE_NDJFMA_CESM.gt.upper_corr_Nino34_PRE_NDJFMA.or.corr_Nino34_HadISST_PRE_NDJFMA_CESM.lt.lower_corr_Nino34_PRE_NDJFMA,corr_Nino34_HadISST_PRE_NDJFMA_CESM,corr_Nino34_HadISST_PRE_NDJFMA_CESM@_FillValue)
  copy_VarCoords(corr_Nino34_HadISST_PRE_NDJFMA_CESM,corr_Nino34_HadISST_PRE_NDJFMA_stippling)

 wks   = gsn_open_wks ("pdf", "Fig1b_Spatial_correlation_HadISST_Nino3.4_VS_CRU4.09_PRCP_NDJFMA_LENS2_95CI")
   res                      = True
   res@mpPerimOn              = True             ; draw box around map
   res@mpGridLineDashPattern  = 2                ; lat/lon lines as dashed
   res@mpOutlineBoundarySets = "GeophysicalAndUSStates"
;   res@mpOutlineBoundarySets = "USStates"
   res@mpNationalLineThicknessF = 2
   res@mpGeophysicalLineThicknessF = 2
;   res@pmTickMarkDisplayMode = "Always"                 ; turn on tickmarks
   res@mpGridAndLimbOn    = False; 
   res@mpFillOn           = False
   res@mpLimitMode       = "LatLon"            ; choose range of map
   res@mpMinLatF  = 25
   res@mpMinLonF  = -126;83;lon2d(0,0)
   res@mpMaxLatF  = 50;10;14;lat2d(nlon-1,nlat-1)
   res@mpMaxLonF  = -66;33;lon2d(0,nlat-1)
   res@gsnDraw =False
   res@gsnFrame=False

  res@tmXBLabelFontHeightF                 = 0.025
  res@tmXBLabelFontThicknessF              = 0.07
  res@tmYLLabelFontHeightF                 = 0.025
  res@tmYLLabelFontThicknessF              = 0.07

  res@tmYLLabelsOn = True
  res@tmYROn = False
  res@tmYLMinorOn  = False
  res@tmYLMode             = "Explicit" ; Set explicit labels
  res@tmYLValues           = (/25,35,45/)
  res@tmYLLabels           = (/"25~S~o~N~N","35~S~o~N~N","45~S~o~N~N"/)

  res@tmXBLabelsOn = True
  res@tmXTOn = False
  res@tmXBMinorOn  = False
  res@tmXBMode             = "Explicit" ; Set explicit labels
  res@tmXBValues           = (/-120,-105,-90,-75/)
  res@tmXBLabels           = (/"120~S~o~N~W","105~S~o~N~W","90~S~o~N~W","75~S~o~N~W"/)
 ;  res@cnLevelSelectionMode = "ManualLevels"        ; manual contour levels
 ;  res@cnLevelSpacingF      = 0.2;        ; contour interval
 ;  res@cnMinLevelValF       = -0.9;         ; min level
 ;  res@cnMaxLevelValF       =  0.9;        ; max level
   res@cnLinesOn            = False
   res@cnLineLabelsOn       = False                  ; turn on line labels
   res@cnInfoLabelOn        = False
   res@cnFillOn             = True                  ; turn on color fill
 ;  res@cnFillPalette        = "CBR_drywet";"CBR_coldhot";"GMT_seis";"CBR_drywet";"precip4_diff_19lev"
 ;  res@lgLabelFontHeightF         = 0.5

   colors=(/"springgreen4","darkseagreen3","darkseagreen1","white","tan","tan3","chocolate4"/)
   res@cnFillOn=True
   res@cnLevelSelectionMode       = "ExplicitLevels" ;?~L~G?~Z?~I?~@?线
   res@cnLevels                   = (/-0.5,-0.3,-0.1,0.1,0.3,0.5/)
   res@lbLabelBarOn         = False
   res@cnFillPalette        = colors
   res@lbLabelBarOn         = False
   res@lbOrientation        = "Vertical"
   res@trGridType="TriangularMesh"
   res@gsnLeftString=""
   res@gsnRightString=""
   res@gsnAddCyclic=False
   res@tiMainString               = "";"Ensemble Mean in SOILWATER_10CM over 1981-2020"
   res@tiMainFontHeightF          = 0.028

   plot_1= gsn_csm_contour_map(wks,corr_Nino34_HadISST_PRE_NDJFMA_CESM,res)
   ;plot_1= gsn_csm_contour_map(wks,avg_corr_Nino34_PRE_NDJFMA,res);corr_Nino34_HadISST_PRE_NDJFMA_CESM,res)

   res2=True
   res2@gsnDraw=False
   res2@gsnFrame=False
   res2@tiMainOn = False
   res2@cnFillOn = True
   res2@cnLinesOn=False
   res2@cnFillMode="AreaFill"
   res2@cnMonoFillPattern   = True        ; Use multiple fill patterns
   res2@cnMonoFillColor     = True         ; Use same fill color
   res2@cnFillPattern = 17
   res2@cnInfoLabelOn = False
   res2@cnMonoFillScale = True
   res2@cnFillScaleF = 1.0
   res2@cnFillDotSizeF=0.0025
   res2@cnFillColor="Black"
   res2@gsnLeftString=""
   res2@gsnRightString=""
   res2@gsnCenterString=""
   res2@gsnAddCyclic=False
   res2@lbLabelBarOn               = False
   res2@cnLineLabelsOn     = False
   plot_1_1= gsn_csm_contour(wks,corr_Nino34_HadISST_PRE_NDJFMA_stippling,res2)
   overlay(plot_1,plot_1_1)

  plots1=new((/1/),graphic)
  plots1(0)=plot_1
  resP2=True
  resP2@gsnPanelLabelBar=True
  ;resP2@lbOrientation        = "Vertical"
  resP2@gsnPanelMainString=" "
  resP2@gsnPanelYWhiteSpacePercent = 3.0
  resP2@gsnPanelTop=0.97
  resP2@gsnPanelBottom=0.17
  resP2@gsnPanelLeft=0.05
  resP2@gsnPanelRight=0.95
  resP2@pmLabelBarOrthogonalPosF   = 0.03;25  
  resP2@pmLabelBarWidthF =  0.84
  resP2@pmLabelBarHeightF = 0.15;0.06 
 gsn_panel(wks,plots1,(/2,2/),resP2)

frame(wks)
end

