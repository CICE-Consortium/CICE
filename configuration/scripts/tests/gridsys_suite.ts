# Test         Grid    PEs        Sets    BFB-compare
smoke          gx3     1x1x100x116   reprosum,run10day
smoke          gx1     32x1x16x16    reprosum,run10day
smoke          gx3     1x1x100x116   reprosum,run10day,gridcd
smoke          gx1     32x1x16x16    reprosum,run10day,gridcd
smoke          gx3     1x1x100x116   reprosum,run10day,gridc
smoke          gx1     32x1x16x16    reprosum,run10day,gridc
smoke          tx1m    32x1          reprosum,run10day,gridc

smoke          gx3     8x2        diag1,run5day
smoke          gx3     8x4        diag1,run5day,debug
restart        gx3     4x2        debug,diag1
restart2       gx1     16x2       debug,diag1
restart        tx1     40x2       diag1
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,nghost2
smoke          gbox12  1x1x12x12  boxchan
smoke          gbox80  4x2        boxchan1e,debug
smoke          gbox80  8x1        boxchan1n
smoke          gbox80  1x1        box2001
smoke          gbox80  2x2        boxwallblock
smoke          gbox80  1x1        boxslotcyl
smoke          gbox80  2x4        boxnodyn
smoke          gbox80  4x2        boxclosed,boxforcee,run1day
smoke          gbox80  4x1        boxclosed,boxforcene,run1day,kmtislands
smoke          gbox80  4x2        boxopen,kmtislands,boxforcee,run1day
smoke          gbox80  6x2        boxopen,kmtislands,boxforcee,run1day,bczerogradient
smoke          gbox80  8x1        boxopen,kmtislands,boxforcee,run1day,bclinearextrap
smoke          gbox80  2x2        boxclosed,boxforcen,run1day,vargrid
smoke          gx3     1x1x25x29  reprosum,run10day,dwblockall  smoke_gx3_1x1x100x116_reprosum_run10day
smoke          gx3     1x1x5x4    reprosum,run10day,dwblockall  smoke_gx3_1x1x100x116_reprosum_run10day
smoke          gx3     1x1x5x4    reprosum,run10day             smoke_gx3_1x1x100x116_reprosum_run10day
smoke          gx1     32x1x16x16 reprosum,run10day,cmplogrest,dwblockall   smoke_gx1_32x1x16x16_reprosum_run10day
smoke          gx1     32x1x16x12 reprosum,run10day,cmplogrest,dwblockall   smoke_gx1_32x1x16x16_reprosum_run10day
smoke          gx1     32x1x16x12 reprosum,run10day,cmplogrest              smoke_gx1_32x1x16x16_reprosum_run10day
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,evp1d smoke_gbox80_8x1_boxforcee_boxopen_debug_kmtislands_run1day
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,nghost2,evp1d smoke_gbox80_8x1_boxforcee_boxopen_debug_kmtislands_nghost2_run1day

smoke          gx3     8x2        diag1,run5day,gridcd
smoke          gx3     8x4        diag1,run5day,debug,gridcd
restart        gx3     4x2        debug,diag1,gridcd
restart2       gx1     16x2       debug,diag1,gridcd
restart        tx1     40x2       diag1,gridcd
restart        tx1m    20x2       diag1,gridcd
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,gridcd
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,nghost2,gridcd
smoke          gbox12  1x1x12x12  boxchan,gridcd
smoke          gbox80  4x2        boxchan1e,debug,gridcd
smoke          gbox80  8x1        boxchan1n,gridcd
smoke          gbox80  1x1        box2001,gridcd
smoke          gbox80  2x2        boxwallblock,gridcd
smoke          gbox80  1x1        boxslotcyl,gridcd
smoke          gbox80  2x4        boxnodyn,gridcd
smoke          gbox80  4x2        boxclosed,boxforcee,run1day,gridcd
smoke          gbox80  4x1        boxclosed,boxforcene,run1day,kmtislands,gridcd
smoke          gbox80  4x2        boxopen,kmtislands,boxforcee,run1day,gridcd
smoke          gbox80  6x2        boxopen,kmtislands,boxforcee,run1day,bczerogradient,gridcd
smoke          gbox80  8x1        boxopen,kmtislands,boxforcee,run1day,bclinearextrap,gridcd
smoke          gbox80  2x2        boxclosed,boxforcen,run1day,vargrid,gridcd
smoke          gx3     1x1x25x29  reprosum,run10day,dwblockall,gridcd  smoke_gx3_1x1x100x116_gridcd_reprosum_run10day
smoke          gx3     1x1x5x4    reprosum,run10day,dwblockall,gridcd  smoke_gx3_1x1x100x116_gridcd_reprosum_run10day
smoke          gx3     1x1x5x4    reprosum,run10day,gridcd             smoke_gx3_1x1x100x116_gridcd_reprosum_run10day
smoke          gx1     32x1x16x16 reprosum,run10day,cmplogrest,dwblockall,gridcd   smoke_gx1_32x1x16x16_gridcd_reprosum_run10day
smoke          gx1     32x1x16x12 reprosum,run10day,cmplogrest,dwblockall,gridcd   smoke_gx1_32x1x16x16_gridcd_reprosum_run10day
smoke          gx1     32x1x16x12 reprosum,run10day,cmplogrest,gridcd              smoke_gx1_32x1x16x16_gridcd_reprosum_run10day
#smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,evp1d,gridcd smoke_gbox80_8x1_boxforcee_boxopen_debug_gridcd_kmtislands_run1day
#smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,nghost2,evp1d,gridcd smoke_gbox80_8x1_boxforcee_boxopen_debug_gridcd_kmtislands_nghost2_run1day

smoke          gx3     8x2        diag1,run5day,gridc
smoke          gx3     8x4        diag1,run5day,debug,gridc
restart        gx3     4x2        debug,diag1,gridc
restart2       gx1     16x2       debug,diag1,gridc
restart        tx1     40x2       diag1,gridc
restart        tx1m    24x2       diag1,gridc
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,gridc
smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,nghost2,gridc
smoke          gbox12  1x1x12x12  boxchan,gridc
smoke          gbox80  4x2        boxchan1e,debug,gridc
smoke          gbox80  8x1        boxchan1n,gridc
smoke          gbox80  1x1        box2001,gridc
smoke          gbox80  2x2        boxwallblock,gridc
smoke          gbox80  1x1        boxslotcyl,gridc
smoke          gbox80  2x4        boxnodyn,gridc
smoke          gbox80  4x2        boxclosed,boxforcee,run1day,gridc
smoke          gbox80  4x1        boxclosed,boxforcene,run1day,kmtislands,gridc
smoke          gbox80  4x2        boxopen,kmtislands,boxforcee,run1day,gridc
smoke          gbox80  6x2        boxopen,kmtislands,boxforcee,run1day,bczerogradient,gridc
smoke          gbox80  8x1        boxopen,kmtislands,boxforcee,run1day,bclinearextrap,gridc
smoke          gbox80  2x2        boxclosed,boxforcen,run1day,vargrid,gridc
smoke          gx3     1x1x25x29  reprosum,run10day,dwblockall,gridc  smoke_gx3_1x1x100x116_gridc_reprosum_run10day
smoke          gx3     1x1x5x4    reprosum,run10day,dwblockall,gridc  smoke_gx3_1x1x100x116_gridc_reprosum_run10day
smoke          gx3     1x1x5x4    reprosum,run10day,gridc             smoke_gx3_1x1x100x116_gridc_reprosum_run10day
smoke          gx1     32x1x16x16 reprosum,run10day,cmplogrest,dwblockall,gridc   smoke_gx1_32x1x16x16_gridc_reprosum_run10day
smoke          gx1     32x1x16x12 reprosum,run10day,cmplogrest,dwblockall,gridc   smoke_gx1_32x1x16x16_gridc_reprosum_run10day
smoke          gx1     32x1x16x12 reprosum,run10day,cmplogrest,gridc              smoke_gx1_32x1x16x16_gridc_reprosum_run10day 
smoke          tx1m    16x1       reprosum,run10day,gridc  smoke_tx1m_32x1_gridc_reprosum_run10day
#smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,evp1d,gridc smoke_gbox80_8x1_boxforcee_boxopen_debug_gridc_kmtislands_run1day
#smoke          gbox80  8x1        debug,boxopen,kmtislands,boxforcee,run1day,nghost2,evp1d,gridc smoke_gbox80_8x1_boxforcee_boxopen_debug_gridc_kmtislands_nghost2_run1day


# wind stress from forcing instead of calculated, on a tripole grid
smoke          tx1m    32x1       reprosum,run5day,strairforce
smoke          tx1m    32x1       reprosum,run5day,strairforce,gridc
smoke          tx1m    32x1       reprosum,run5day,strairforce,gridcd
smoke          tx1m    16x1       reprosum,run5day,strairforce,cmplogrest          smoke_tx1m_32x1_reprosum_run5day_strairforce
smoke          tx1m    16x1       reprosum,run5day,strairforce,gridc,cmplogrest    smoke_tx1m_32x1_gridc_reprosum_run5day_strairforce
smoke          tx1m    16x1       reprosum,run5day,strairforce,gridcd,cmplogrest   smoke_tx1m_32x1_gridcd_reprosum_run5day_strairforce
