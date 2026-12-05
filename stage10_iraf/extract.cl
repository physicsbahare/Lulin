noao
twodspec
apextract
set imtype = "fits"
set uparm = "./uparm/"
apextract.dispaxis = 1
apextract.logfile = "apextract.log"
apextract.verbose = yes
apall("g191", nfind=1, output="g191_science", interactive=no, find=yes, recenter=no, resize=no, edit=no, trace=yes, fittrace=no, extract=yes, extras=yes, review=no, line=1000, nsum=40, lower=-12, upper=12, b_sample="-120:-80,80:120", t_nsum=40, t_step=15, t_nlost=10, t_order=3, t_niterate=4, background="fit", readnoise="8.5", gain="1.005604267", weights="none")
apall("yz", nfind=1, output="yz_science", interactive=no, find=yes, recenter=no, resize=no, edit=no, trace=yes, fittrace=no, extract=yes, extras=yes, review=no, line=1000, nsum=40, lower=-12, upper=12, b_sample="-120:-80,80:120", t_nsum=40, t_step=15, t_nlost=10, t_order=3, t_niterate=4, background="fit", readnoise="8.5", gain="1.005604267", weights="none")
apall("lamp", nfind=1, output="g191_arc", references="g191", interactive=no, find=no, recenter=no, resize=no, edit=no, trace=no, fittrace=no, extract=yes, extras=no, review=no, background="none")
apall("lamp", nfind=1, output="yz_arc", references="yz", interactive=no, find=no, recenter=no, resize=no, edit=no, trace=no, fittrace=no, extract=yes, extras=no, review=no, background="none")
print("EXTRACTIONS FINISHED")
logout
