begin

  LENS2_ensemble_path = "/data2/yjiang/derived_variables/SOILWATER_200CM/"
  soilwater_1930_1969_Southwest_JJA=new((/50,192,288/),"float")
  soilwater_2030_2069_Southwest_JJA=new((/50,192,288/),"float")

  f1 = addfiles(LENS2_ensemble_path + "b.e21.f09_g17.LE2-001.clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  lat = f1[:]->lat
  lon = f1[:]->lon

  n_members = 50
  do member =1 , n_members
  member_id = tostring_with_format(member, "%.3d")
  print("Processing ensemble member: "+member_id)
  LENS2_SOILWATER_200CM = addfiles(LENS2_ensemble_path + "b.e21.f09_g17.LE2-" + member_id + ".clm2.h0.SOILWATER_200CM.185001-210012.nc", "r")
  soilwater_200cm=LENS2_SOILWATER_200CM[:]->SOILWATER_200CM(:,:,:);1850-2100
  soilwater_200cm_JJA=month_to_season(soilwater_200cm,"JJA")

  soilwater_200cm_JJA_40Yr_mean=dim_avg_n_Wrap(soilwater_200cm_JJA(135:174,:,:),0)
  soilwater_200cm_JJA_40Yr_std =dim_stddev_n_Wrap(soilwater_200cm_JJA(135:174,:,:),0)
  soilwater_200cm_JJA_40Yr_std=where(soilwater_200cm_JJA_40Yr_std.eq.0,soilwater_200cm_JJA_40Yr_std@_FillValue,soilwater_200cm_JJA_40Yr_std)

  soilwater_200cm_JJA_40Yr_mean_3d=conform(soilwater_200cm_JJA,soilwater_200cm_JJA_40Yr_mean,(/1,2/))
  copy_VarCoords(soilwater_200cm_JJA,soilwater_200cm_JJA_40Yr_mean_3d)
  soilwater_200cm_JJA_40Yr_std_3d=conform(soilwater_200cm_JJA,soilwater_200cm_JJA_40Yr_std,(/1,2/))
  copy_VarCoords(soilwater_200cm_JJA,soilwater_200cm_JJA_40Yr_std_3d)
  SAI_soilwater_200cm_JJA=(soilwater_200cm_JJA-soilwater_200cm_JJA_40Yr_mean_3d)/soilwater_200cm_JJA_40Yr_std_3d
  copy_VarCoords(soilwater_200cm_JJA,SAI_soilwater_200cm_JJA)

  SAI_soilwater_200cm_JJA_1930_1969 = dim_avg_n_Wrap(SAI_soilwater_200cm_JJA(80:119,:,:),0)
  SAI_soilwater_200cm_JJA_2030_2069 = dim_avg_n_Wrap(SAI_soilwater_200cm_JJA(180:219,:,:),0)
 
  soilwater_1930_1969_Southwest_JJA(member-1,:,:)=SAI_soilwater_200cm_JJA_1930_1969
  soilwater_2030_2069_Southwest_JJA(member-1,:,:)=SAI_soilwater_200cm_JJA_2030_2069

  end do
 plot_JJA_1930_1969= dim_avg_n_Wrap(soilwater_1930_1969_Southwest_JJA,(/0/))
 plot_JJA_2030_2069= dim_avg_n_Wrap(soilwater_2030_2069_Southwest_JJA,(/0/))

 wks   = gsn_open_wks ("x11", "Fig3b_JJA_spatial_1930-1969_2030-2060_40yr_Ref_soilwater_LENS2")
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
   res@cnFillOn             = True  

   colors=(/"chocolate4","sienna3","tan3","tan","white","darkseagreen1","darkseagreen3","springgreen4","darkgreen"/)  
   res@cnFillOn=True
   res@cnLevelSelectionMode       = "ExplicitLevels" ;?~L~G?~Z?~I?~@?线
   res@cnLevels                   = (/-1.0,-0.6,-0.3,-0.1,0.1,0.3,0.6,1.0/)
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
   plot_1= gsn_csm_contour_map(wks,plot_JJA_1930_1969,res)
   plot_2= gsn_csm_contour_map(wks,plot_JJA_2030_2069,res)
 plots1=new((/2/),graphic)
   plots1(0)=plot_1
   plots1(1)=plot_2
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

