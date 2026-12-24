"""Generates src/physics/elements_118.inc: effective reference data for Z=1..118.
Atomic weights/mass numbers are standard/most-stable values; ionization, polarizability,
vdW radii and electronegativity are measured reference values where available and effective
periodic-trend estimates otherwise (superheavy elements are predicted/estimated). Nuclear
binding is derived in C++ by the semi-empirical liquid-drop formula from Z and A.
"""
symbols = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
names = ["Hydrogen","Helium","Lithium","Beryllium","Boron","Carbon","Nitrogen","Oxygen","Fluorine","Neon",
" Sodium".strip(),"Magnesium","Aluminium","Silicon","Phosphorus","Sulfur","Chlorine","Argon","Potassium","Calcium",
"Scandium","Titanium","Vanadium","Chromium","Manganese","Iron","Cobalt","Nickel","Copper","Zinc",
"Gallium","Germanium","Arsenic","Selenium","Bromine","Krypton","Rubidium","Strontium","Yttrium","Zirconium",
"Niobium","Molybdenum","Technetium","Ruthenium","Rhodium","Palladium","Silver","Cadmium","Indium","Tin",
"Antimony","Tellurium","Iodine","Xenon","Caesium","Barium","Lanthanum","Cerium","Praseodymium","Neodymium",
"Promethium","Samarium","Europium","Gadolinium","Terbium","Dysprosium","Holmium","Erbium","Thulium","Ytterbium",
"Lutetium","Hafnium","Tantalum","Tungsten","Rhenium","Osmium","Iridium","Platinum","Gold","Mercury",
"Thallium","Lead","Bismuth","Polonium","Astatine","Radon","Francium","Radium","Actinium","Thorium",
"Protactinium","Uranium","Neptunium","Plutonium","Americium","Curium","Berkelium","Californium","Einsteinium","Fermium",
"Mendelevium","Nobelium","Lawrencium","Rutherfordium","Dubnium","Seaborgium","Bohrium","Hassium","Meitnerium","Darmstadtium",
"Roentgenium","Copernicium","Nihonium","Flerovium","Moscovium","Livermorium","Tennessine","Oganesson"]
masses = [1.008,4.0026,6.94,9.0122,10.81,12.011,14.007,15.999,18.998,20.180,
22.990,24.305,26.982,28.085,30.974,32.06,35.45,39.948,39.098,40.078,
44.956,47.867,50.942,51.996,54.938,55.845,58.933,58.693,63.546,65.38,
69.723,72.630,74.922,78.971,79.904,83.798,85.468,87.62,88.906,91.224,
92.906,95.95,98.0,101.07,102.91,106.42,107.87,112.41,114.82,118.71,
121.76,127.60,126.90,131.29,132.91,137.33,138.91,140.12,140.91,144.24,
145.0,150.36,151.96,157.25,158.93,162.50,164.93,167.26,168.93,173.05,
174.97,178.49,180.95,183.84,186.21,190.23,192.22,195.08,196.97,200.59,
204.38,207.2,208.98,209.0,210.0,222.0,223.0,226.0,227.0,232.04,
231.04,238.03,237.0,244.0,243.0,247.0,247.0,251.0,252.0,257.0,
258.0,259.0,266.0,267.0,268.0,269.0,270.0,277.0,278.0,281.0,
282.0,285.0,286.0,289.0,290.0,293.0,294.0,294.0]
# First ionization energies [eV] (measured where known; superheavy/estimated at tail)
ion = [13.598,24.587,5.392,9.323,8.298,11.260,14.534,13.618,17.423,21.565,
5.139,7.646,5.986,8.152,10.487,10.360,12.968,15.760,4.341,6.113,
6.561,6.828,6.746,6.767,7.434,7.902,7.881,7.640,7.726,9.394,
5.999,7.899,9.789,9.752,11.814,14.000,4.177,5.695,6.217,6.634,
6.759,7.092,7.280,7.361,7.459,8.337,7.576,8.994,5.786,7.344,
8.608,9.010,10.451,12.130,3.894,5.212,5.577,5.539,5.464,5.525,
5.55,5.64,5.67,6.15,5.86,5.94,6.02,6.11,6.18,6.25,
5.43,6.83,7.55,7.86,7.83,8.44,8.97,8.96,9.23,10.44,
6.11,7.42,7.29,8.41,9.32,10.75,4.07,5.28,5.17,6.08,
5.89,6.19,6.27,6.03,5.97,5.99,6.20,6.28,6.42,6.50,
6.58,6.65,4.96,6.0,6.8,7.8,7.7,7.6,7.0,7.0,
7.0,7.0,5.8,5.8,5.8,5.8,6.0,6.0]
# Static dipole polarizability volumes [A^3]
pol = [0.667,0.205,24.3,5.6,3.03,1.76,1.10,0.802,0.557,0.396,
24.1,10.6,6.8,5.38,3.63,2.90,2.18,1.64,43.1,22.8,
17.8,14.6,12.4,11.6,9.4,8.4,7.5,6.8,6.1,5.75,
8.12,6.07,4.31,3.77,3.05,2.48,47.3,27.6,22.7,17.9,
15.7,12.8,11.4,9.6,8.6,4.8,7.2,7.36,10.2,7.7,
6.6,5.5,5.35,4.04,59.6,39.0,31.1,27.0,26.0,24.0,
22.7,21.0,19.9,19.0,18.0,17.1,16.0,15.0,14.0,12.6,
13.0,16.0,13.1,11.1,9.7,8.7,7.6,6.5,5.8,5.4,
7.6,6.8,7.4,6.8,6.0,5.3,50.0,38.0,32.0,27.0,
25.0,24.9,22.0,20.0,18.0,17.0,16.0,15.0,14.0,13.0,
12.0,11.0,10.0,12.0,10.0,9.0,8.0,7.0,6.0,5.5,
5.0,4.5,5.0,5.0,5.0,5.0,5.0,4.0]
# Neutral vdW radii [pm] (Bondi-type reference + periodic estimates)
vdw = [120,140,182,153,192,170,155,152,147,154,227,173,184,210,180,180,175,188,275,231,
211,187,179,189,197,204,200,163,140,139,187,211,185,190,185,202,303,249,219,186,
198,217,216,205,205,163,172,158,193,217,206,206,198,216,343,268,240,235,239,229,
236,239,231,233,225,228,226,226,222,222,217,208,200,193,217,216,202,175,166,155,
196,202,207,197,202,220,348,283,260,237,243,240,221,243,244,245,244,245,245,245,
246,246,246,246,246,246,246,246,246,246,246,246,246,246,246,246,246,246]
eneg = [2.20,0,0.98,1.57,2.04,2.55,3.04,3.44,3.98,0,0.93,1.31,1.61,1.90,2.19,2.58,3.16,0,0.82,1.00,
1.36,1.54,1.63,1.66,1.55,1.83,1.88,1.91,1.90,1.65,1.81,2.01,2.18,2.55,2.96,0,0.82,0.95,1.22,1.33,
1.6,2.16,1.9,2.2,2.28,2.20,1.93,1.69,1.78,1.96,2.05,2.1,2.66,0,0.79,0.89,1.10,1.12,1.13,1.14,
1.13,1.17,1.2,1.2,1.1,1.22,1.23,1.24,1.25,1.1,1.27,1.3,1.5,2.36,1.9,2.2,2.20,2.28,2.54,2.00,
1.62,2.33,2.02,2.0,2.2,0,0.7,0.9,1.1,1.3,1.5,1.38,1.36,1.28,1.13,1.28,1.3,1.3,1.3,1.3,
1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3,1.3]
assert len(symbols)==len(names)==len(masses)==len(ion)==len(pol)==len(vdw)==len(eneg)==118, (len(symbols),len(names),len(masses),len(ion),len(pol),len(vdw),len(eneg))
# Elements with no stable isotopes: Tc(43), Pm(61), Po(84)..Og(118)
no_stable = {43,61} | set(range(84,119))
lines = ["// AUTO-GENERATED by tools/physics/gen_elements.py — effective reference data for Z=1..118.",
         "// Ionization/polarizability/vdW/electronegativity are measured where known, otherwise",
         "// periodic-trend effective estimates; superheavy values are predicted placeholders.",
         "static const ElementRec ELEMENTS[] = {"]
for i,z in enumerate(range(1,119)):
    A = int(round(masses[i]))
    if z > 92: A = int(round(masses[i]))
    radio = "true" if z in no_stable else "false"
    lines.append(f'    {{"{symbols[i]}", "{names[i]}", {z}, {masses[i]*1e-3:.6g}, {ion[i]:.3f}, {pol[i]:.3g}, {vdw[i]:.0f}.0, {eneg[i]:.2f}, 0.0, {A}, {radio}}},')
lines.append("};")
open('src/physics/elements_118.inc','w',encoding='utf-8').write('\n'.join(lines)+'\n')
print('wrote', len(lines), 'lines')
