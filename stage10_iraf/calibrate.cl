noao
onedspec
set imtype = "fits"
set uparm = "./uparm/"
autoidentify("g191_arc", "6230.", "1.24", "no", coordlist="g191_fit_lines.dat", units="angstroms", interactive="no", fwidth=6., cradius=8., function="legendre", order=3, niterate=3, logfile="identify.log")
autoidentify("yz_arc", "6230.", "1.24", "no", coordlist="yz_fit_lines.dat", units="angstroms", interactive="no", fwidth=6., cradius=8., function="legendre", order=3, niterate=3, logfile="identify.log")
hedit("g191_science", "REFSPEC1", "g191_arc", add=yes, verify=no, show=yes, update=yes)
hedit("yz_science", "REFSPEC1", "yz_arc", add=yes, verify=no, show=yes, update=yes)
dispcor("g191_science", "g191_disp", linearize=no, verbose=yes)
dispcor("yz_science", "yz_disp", linearize=no, verbose=yes)
print("DISPERSION FINISHED")
logout
