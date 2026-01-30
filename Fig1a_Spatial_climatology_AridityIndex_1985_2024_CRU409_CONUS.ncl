;;;  This NCL script is used to plot spatial pattern of Aridity Index over CONUS
;;;  over 1985-2024 in the CONUS
;;;  Created by Dr. Yelin Jiang at Lamont
;;;  June 22, 2025
;;;---------------------------------------------------------------------------
;;;---------------------------------------------------------------------------
;;;---------------------------------------------------------------------------

begin

  CRU_path = "/data1/yjiang/Observations/CRU/CRU4.09/"
  CRU_PRE = addfiles(CRU_path + "cru_ts4.09.1901.2024.pre.dat.nc","r")
  CRU_PET = addfiles(CRU_path + "cru_ts4.09.1901.2024.pet.dat.nc","r")

  lat=CRU_PRE[:]->lat
  lon=CRU_PRE[:]->lon

  lat_Region1 = ind(lat .ge. 34.5 .and. lat .le. 42)
  lon_Region1 = ind(lon .ge. -124.5 .and. lon .le. -120)
  lat_Region2 = ind(lat .ge. 26.5 .and. lat .le. 36)
  lon_Region2 = ind(lon .ge. -120 .and. lon .le. -98.5)
  lat_Region3 = ind(lat .ge. 28 .and. lat .le. 36)
  lon_Region3 = ind(lon .ge. -98.5 .and. lon .le. -77)

  ; Calculate the cosine of latitude values
  rad=4.0*atan(1.0)/180.0
  clat_CRU= cos(lat*rad)
  PRE=CRU_PRE[:]->pre(1008:,:,:);1985-2024
  PET_1=CRU_PET[:]->pet(1008:,:,:)
  PET=PET_1*30
  copy_VarCoords(PET_1,PET)
  PET=where(PET.eq.0,PET@_FillValue,PET)
  AI=PRE/PET
  copy_VarCoords(PRE,AI)
  printMinMax(AI,0)

  AI_Subregion1=avg(wgt_areaave(AI(:,lat_Region1,lon_Region1),clat_CRU(lat_Region1),1.0,0))
  AI_Subregion2=avg(wgt_areaave(AI(:,lat_Region2,lon_Region2),clat_CRU(lat_Region2),1.0,0))
  AI_Subregion3=avg(wgt_areaave(AI(:,lat_Region3,lon_Region3),clat_CRU(lat_Region3),1.0,0))

print(AI_Subregion1)
print(AI_Subregion2)
print(AI_Subregion3)

  AI_avg=dim_avg_n_Wrap(AI,0) 
  printVarSummary(AI_avg)

wks   = gsn_open_wks ("pdf", "Fig1a_Spatial_climatology_AridityIndex_1985_2024_CRU409_CONUS")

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
  ; res@cnLevelSelectionMode = "ManualLevels"        ; manual contour levels
  ; res@cnLevelSpacingF      = 0.2;40.0;        ; contour interval
  ; res@cnMinLevelValF       = 0.0 ;         ; min level
  ; res@cnMaxLevelValF       = 1.6;        ; max level
   res@cnLinesOn            = False
   res@cnLineLabelsOn       = False                  ; turn on line labels
   res@cnInfoLabelOn        = False

   res@cnFillOn             = True                  ; turn on color fill

   colors=(/"chocolate4","tan3","tan","lightgoldenrodyellow","darkseagreen3"/)

   res@cnFillOn=True
   res@cnLevelSelectionMode       = "ExplicitLevels" ;?~L~G?~Z?~I?~@?线
   res@cnLevels                   = (/0.05,0.2,0.5,0.65/)
   res@lbLabelBarOn         = False
   res@cnFillPalette        = colors
  ; res@cnFillPalette        = "precip2_17lev";"CBR_drywet";"GMT_seis";"spread_15lev";"CBR_drywet"

   res@lbLabelBarOn         = False
   res@lbOrientation        = "Vertical"
   res@trGridType="TriangularMesh"
   res@gsnLeftString=""
   res@gsnRightString=""
   res@gsnAddCyclic=False
   res@tiMainString               = "CRU4.09 Aridity Index over 1985-2024"
   res@tiMainFontHeightF          = 0.028

   plot_1 = gsn_csm_contour_map(wks,AI_avg,res)

   gsres                    =True
   gsres@gsLineColor        ="black"
   gsres@gsLineThicknessF   = 4;4.5
   txres                    =True
   txres@txFontHeightF      =0.05;3;;;;28;4;25;1
   txres@txFont             =21

   lat1 =(/34.5,34.5,42,42,34.5/)
   lon1 =(/-124.5,-120,-120,-124.5,-124.55/)
   lat2 =(/26.5,26.5,36,36,26.5/)
   lon2 =(/-120,-98.5,-98.5,-120,-120/)
   lat3 =(/28,28,36,36,28/)
   lon3 =(/-98.5,-77,-77,-98.5,-98.5/)

   txres@txFontColor=gsres@gsLineColor
   text1=gsn_add_text(wks,plot_1,"",-122.25,38.25,txres)
   text2=gsn_add_text(wks,plot_1,"",-109.25,31.25,txres)
   text3=gsn_add_text(wks,plot_1,"",-87.75,32,txres)

    dum1 =gsn_add_polyline(wks,plot_1,lon1,lat1,gsres)
    dum2 =gsn_add_polyline(wks,plot_1,lon2,lat2,gsres)
    dum3 =gsn_add_polyline(wks,plot_1,lon3,lat3,gsres)
 plots=new((/1/),graphic)
 plots(0)=plot_1

 resP=True
 resP@gsnPanelLabelBar=True

;  resP@gsnPanelXWhiteSpacePercent = 1.0
  resP@gsnPanelYWhiteSpacePercent = 3.0;2.5;
;  resP@gsnPanelMainString="Ensemble Mean in SOILWATER_10CM over 1981-2020"
;  resP@lbOrientation        = "Vertical"
  resP@gsnPanelTop=0.97
  resP@gsnPanelBottom=0.17
  resP@gsnPanelLeft=0.05
  resP@gsnPanelRight=0.95
  resP@pmLabelBarOrthogonalPosF   = 0.03;25  
  resP@pmLabelBarWidthF =  0.84
  resP@pmLabelBarHeightF = 0.15;0.06 

  gsn_panel(wks,plots,(/2,2/),resP)

frame(wks)

end

