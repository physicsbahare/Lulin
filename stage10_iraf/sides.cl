noao
twodspec
apextract
onedspec
set imtype = "fits"
set uparm = "./uparm/"
apextract.dispaxis = 1
apextract.logfile = "apextract.log"
apall("lamp", nfind=1, output="g191_arc_lo", references="g191_lo", interactive=no, find=no, recenter=no, resize=no, edit=no, trace=no, fittrace=no, extract=yes, extras=no, review=no, background="none")
apall("lamp", nfind=1, output="g191_arc_hi", references="g191_hi", interactive=no, find=no, recenter=no, resize=no, edit=no, trace=no, fittrace=no, extract=yes, extras=no, review=no, background="none")
apall("lamp", nfind=1, output="yz_arc_lo", references="yz_lo", interactive=no, find=no, recenter=no, resize=no, edit=no, trace=no, fittrace=no, extract=yes, extras=no, review=no, background="none")
apall("lamp", nfind=1, output="yz_arc_hi", references="yz_hi", interactive=no, find=no, recenter=no, resize=no, edit=no, trace=no, fittrace=no, extract=yes, extras=no, review=no, background="none")
reidentify("g191_arc", "g191_arc_lo,g191_arc_hi", interactive=no, refit=yes, shift=INDEF, search=10., addfeatures=no, cradius=8., nlost=4, verbose=yes, logfiles="reidentify.log")
reidentify("yz_arc", "yz_arc_lo,yz_arc_hi", interactive=no, refit=yes, shift=INDEF, search=10., addfeatures=no, cradius=8., nlost=4, verbose=yes, logfiles="reidentify.log")
print("SIDE CALIBRATION FINISHED")
logout
