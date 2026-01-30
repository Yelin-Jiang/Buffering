 begin

  LENS2_ensemble_path = "/data2/yjiang/derived_variables/SOILWATER_200CM/"
  soilwater_200cm_Southwest_JJA=new((/50,251/),"float")
  soilwater_200cm_Southwest_ANN=new((/50,251/),"float")
  f1 = addfiles(LENS2_ensemble_path + "b.e21.f09_g17.LE2-001.clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  lat = f1[:]->lat
  lon = f1[:]->lon

  rad=4.0*atan(1.0)/180.0
  clat_CESM= cos(lat*rad)
;;;----------------------------------------------------------------------------------------------
;;;Sub-region 1
;;;----------------------------------------------------------------------------------------------
  lat_Southwest = ind(lat .ge. 34.5 .and. lat .le. 42)
  lon_Southwest = ind(lon .ge. 235.5 .and. lon .le. 240)
 ; lat_Southwest = ind(lat .ge. 26.5 .and. lat .le. 36)
 ; lon_Southwest = ind(lon .ge. 240 .and. lon .le. 261.5)

  n_members = 50     
  do member =1 , n_members
  member_id = tostring_with_format(member, "%.3d")
  print("Processing ensemble member: "+member_id)
  LENS2_SOILWATER_200CM = addfiles(LENS2_ensemble_path + "b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  soilwater_200cm=LENS2_SOILWATER_200CM[:]->SOILWATER_200CM(:,:,:);1850-2100
  soilwater_200cm_ANN=month_to_annual(soilwater_200cm,1)
  soilwater_200cm_JJA=month_to_season(soilwater_200cm,"JJA")

  soilwater_200cm_JJA_1985_2024_mean=dim_avg_n_Wrap(soilwater_200cm_JJA(135:174,:,:),0)
  soilwater_200cm_JJA_1985_2024_std=dim_stddev_n_Wrap(soilwater_200cm_JJA(135:174,:,:),0)
  soilwater_200cm_JJA_1985_2024_std=where(soilwater_200cm_JJA_1985_2024_std.eq.0,soilwater_200cm_JJA_1985_2024_std@_FillValue,soilwater_200cm_JJA_1985_2024_std)
  soilwater_200cm_JJA_1985_2024_mean_3d=conform(soilwater_200cm_JJA,soilwater_200cm_JJA_1985_2024_mean,(/1,2/))
  copy_VarCoords(soilwater_200cm_JJA,soilwater_200cm_JJA_1985_2024_mean_3d)
  soilwater_200cm_JJA_1985_2024_std_3d=conform(soilwater_200cm_JJA,soilwater_200cm_JJA_1985_2024_std,(/1,2/))
  copy_VarCoords(soilwater_200cm_JJA,soilwater_200cm_JJA_1985_2024_std_3d)
  SAI_soilwater_200cm_JJA=(soilwater_200cm_JJA-soilwater_200cm_JJA_1985_2024_mean_3d)/soilwater_200cm_JJA_1985_2024_std_3d
  copy_VarCoords(soilwater_200cm_JJA,SAI_soilwater_200cm_JJA)

  soilwater_200cm_ANN_1985_2024_mean=dim_avg_n_Wrap(soilwater_200cm_ANN(135:174,:,:),0)
  soilwater_200cm_ANN_1985_2024_std=dim_stddev_n_Wrap(soilwater_200cm_ANN(135:174,:,:),0)
  soilwater_200cm_ANN_1985_2024_std=where(soilwater_200cm_ANN_1985_2024_std.eq.0,soilwater_200cm_ANN_1985_2024_std@_FillValue,soilwater_200cm_ANN_1985_2024_std)
  soilwater_200cm_ANN_1985_2024_mean_3d=conform(soilwater_200cm_ANN,soilwater_200cm_ANN_1985_2024_mean,(/1,2/))
  copy_VarCoords(soilwater_200cm_ANN,soilwater_200cm_ANN_1985_2024_mean_3d)
  soilwater_200cm_ANN_1985_2024_std_3d=conform(soilwater_200cm_ANN,soilwater_200cm_ANN_1985_2024_std,(/1,2/))
  copy_VarCoords(soilwater_200cm_ANN,soilwater_200cm_ANN_1985_2024_std_3d)
  SAI_soilwater_200cm_ANN=(soilwater_200cm_ANN-soilwater_200cm_ANN_1985_2024_mean_3d)/soilwater_200cm_ANN_1985_2024_std_3d
  copy_VarCoords(soilwater_200cm_ANN,SAI_soilwater_200cm_ANN)


  SAI_soilwater_200cm_JJA_Southwest = wgt_areaave(SAI_soilwater_200cm_JJA(:, lat_Southwest, lon_Southwest),clat_CESM(lat_Southwest),1.0,0)
  soilwater_200cm_Southwest_JJA(member-1,:)=SAI_soilwater_200cm_JJA_Southwest
  SAI_soilwater_200cm_ANN_Southwest = wgt_areaave(SAI_soilwater_200cm_ANN(:, lat_Southwest, lon_Southwest),clat_CESM(lat_Southwest),1.0,0)
  soilwater_200cm_Southwest_ANN(member-1,:)=SAI_soilwater_200cm_ANN_Southwest
 
 end do

 print("Determining the top and bottom of the 95% confidence interval ")
 ;;;;Determining the top and bottom of the 95% confidence interval 
 avg_soilwater_200cm_Southwest_JJA= dim_avg_n_Wrap(soilwater_200cm_Southwest_JJA,(/0/))
 avg_soilwater_200cm_Southwest_ANN= dim_avg_n_Wrap(soilwater_200cm_Southwest_ANN,(/0/))
 stddev_soilwater_200cm_Southwest_JJA=dim_stddev_n_Wrap(soilwater_200cm_Southwest_JJA,(/0/))
 top_soilwater_200cm_Southwest_JJA=avg_soilwater_200cm_Southwest_JJA+1.96*stddev_soilwater_200cm_Southwest_JJA
 bot_soilwater_200cm_Southwest_JJA=avg_soilwater_200cm_Southwest_JJA-1.96*stddev_soilwater_200cm_Southwest_JJA

 plot_soilwater_200cm_JJA=new((/4,141/),"float")
 plot_soilwater_200cm_JJA(0,:)=avg_soilwater_200cm_Southwest_ANN(80:220)
 plot_soilwater_200cm_JJA(1,:)=avg_soilwater_200cm_Southwest_JJA(80:220)
 plot_soilwater_200cm_JJA(2,:)=bot_soilwater_200cm_Southwest_JJA(80:220)
 plot_soilwater_200cm_JJA(3,:)=top_soilwater_200cm_Southwest_JJA(80:220)

print(avg_soilwater_200cm_Southwest_JJA(80:119))
print(avg_soilwater_200cm_Southwest_JJA(135:174))
print(avg_soilwater_200cm_Southwest_JJA(180:219))

print(avg_soilwater_200cm_Southwest_ANN(80:119))
print(avg_soilwater_200cm_Southwest_ANN(135:174))
print(avg_soilwater_200cm_Southwest_ANN(180:219))

wks = gsn_open_wks("x11","Fig3a_JJA_ANN_temporal_1850-2100_soilwater_LENS2_Ref1985_2024_Region1")
  res                        = True
  res@gsnMaximize = True
  res@xyMonoLineColor    = False             ; want colored lines
  res@xyLineColors       =(/"black","chocolate4"/);,"Blue"/) ;(/"Red","Blue","Black"/) ; colors chosen
  res@xyLineThicknesses  =(/3,3/);.,3./) 
  res@xyDashPatterns     = (/0,0/);.,0./)

  res@tmYUseLeft           = False   ; Make right axis independent of left
  res@tmYLOn               = True   ; Turn off left tickmarks
  res@tmYROn               = False    ; Turn on right tickmarks
  res@tmXTOn               = False   ; Turn off top tickmarks
  res@tmYLLabelsOn         = True   ; Turn off left labels
  res@tmYRLabelsOn         = False    ; Turn on right labels
  res@tmYRMinorOn          = False   ; Turn off minor ticks on Y axis
  res@tmYRLabelFontHeightF = 0.015   ; Increase font height
  res@tmYRLabelDeltaF      = 2.0     ; Increase space b/w ticks and labels
  res@tmYRLabelJust        = "CenterRight"   ; right-justify labels
  res@xyLineThicknessF     = 2.0   ; Twice as thick

  res@tmYLMinorOn               = False
  res@gsnDraw =False    ; don't draw yet
  res@gsnFrame=False    ; don't advance frame yet
  res@trXMinF        = 1  ; set minimum X-axis value
  res@trXMaxF        = 141;89  ; set maximum X-axis value
  res@gsnYRefLine=0
  res@gsnYRefLineDashPattern=2
  time=ispan(1,141,1);90,1)
  res@tmXBMode="Explicit"
;
;  res@tmXBValues=(/1,21,41,61,81,101,121,141,161,181,201,221,241/);,39,49,59,69,79/)
;  res@tmXBLabels=(/1850,1870,1890,1910,1930,1950,1970,1990,2010,2030,2050,2070,2090/)

  res@tmXBValues=(/1,21,41,61,81,101,121,141/);,39,49,59,69,79/)
  res@tmXBLabels=(/1930,1950,1970,1990,2010,2030,2050,2070/)
  res@vpHeightF=2.4
  res@vpWidthF=9.6;3.2

;  res@tmYLMajorOutwardLengthF = 0.0   
  res@tmYLMajorLengthF        = 0.05
 ; res@tmXBMajorOutwardLengthF = 0.0  
  res@tmXBMajorLengthF        = 0.05

  res@gsnLeftString="";"b) Annual soilwater_200cm over 1851-2100"
  res@gsnLeftStringFontHeightF=0.075;15
  res@trYMaxF         =  2.5 
  res@trYMinF         = -2.5
  plot_1 = gsn_csm_xy (wks,time,plot_soilwater_200cm_JJA(0:1,:),res)
  delete(res@xyLineColors)
  res@gsnXYFillOpacities=0.1
  res@gsnXYFillColors = "chocolate4"
  res@xyLineColor     = -1
  plot_2  = gsn_csm_xy (wks,time,plot_soilwater_200cm_JJA(2:3,:),res)
  overlay(plot_1,plot_2)
; Manually create and attach legend
;***************************************************** 
;  res_text                    = True                  ; text mods desired
;  res_text@txFontHeightF      = 0.02;28;2                 ; change text size
;  res_text@txJust             = "CenterLeft"          ; text justification
;
;  res_lines                   = True                  ; polyline mods desired
;  res_lines@gsLineDashPattern = 0.                    ; solid line
;  res_lines@gsLineThicknessF  = 4.;3.                    ; line thicker
;  res_lines@gsLineColor       = "red"                 ; line color
;
;  xx = (/180.0,210.0/)
;  yy = (/25.75,25.75/)
;  dum1 = gsn_add_polyline(wks,plot_1,xx,yy,res_lines)              ; add polyline
;      dum2 = gsn_add_text(wks,plot_1,"Southwest",195,25.75,res_text); add text
;
;  yy = (/25.5,25.5/)
;  res_lines@gsLineColor       = "blue"                                 ; change to blue
;  dum3 = gsn_add_polyline(wks,plot_1,xx,yy,res_lines)                ; add polyline
;      dum4 = gsn_add_text(wks,plot_1,"South",195,25.5,res_text)       ; add text

 plots=new((/1/),graphic)
 plots(0)=plot_1

resP=True
  resP@gsnPanelMainString=" "

  resP@gsnPanelLabelBar=True
  resP@lbOrientation        = "Vertical"
  resP@gsnFrame=False
  ;resP@gsnPanelTop=0.8
  ;resP@gsnPanelBottom=0.15
; resP@gsnPanelXWhiteSpacePercent = 3.0
 resP@gsnPanelYWhiteSpacePercent = 7.0
  resP@gsnPanelLeft=0.05
  resP@gsnPanelRight=0.95
  gsn_panel(wks,plots,(/1,1/),resP)
  frame(wks)
end



