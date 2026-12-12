# -------------------------
#  KAIROS POWER PEBBLE BED
# -------------------------

import openmc

xs_path = '/home/jpontes/xs_libraries/endfb-viii.0-hdf5/cross_sections.xml' # path to cross section library

# TRISO

kernel_radius = 212.5e-4
buffer_thickness = 100e-4
in_pyc_thickness = 40e-4
sic_thickness = 35e-4
out_pyc_thickness = 40e-4

TRISO_radii = [kernel_radius, 
               kernel_radius+buffer_thickness, 
               kernel_radius+buffer_thickness+in_pyc_thickness, 
               kernel_radius+buffer_thickness+in_pyc_thickness+sic_thickness, 
               kernel_radius+buffer_thickness+in_pyc_thickness+sic_thickness+out_pyc_thickness]
fuel_enrichment = 15 #19.75

# PEBBLE
inner_graphite_radius = 2.07 #cm
fuel_region_radius = 2.7 #cm 
outer_graphite_radius = 3 #cm  
pebble_diameter = 6 # cm

# CORE 

core_cylinder_radius = 126 #
core_outer_radius = 150 
core_height = 250 #84 #cm

axial_reflector_thickness = 20.0

reflector_radius = core_outer_radius - 4
reflector_top = core_height + axial_reflector_thickness

#    MATERIALS

T_avg = 620+273.15

Tfuel = T_avg
Tmod = T_avg
Tcool = T_avg
Tref = T_avg

materials_list = []

#Kernel
UO2 = openmc.Material(name='UO2')
UO2.add_element('U', 1, enrichment=fuel_enrichment)
UO2.add_element('O', 2)
UO2.set_density('g/cm3', 10.4)
UO2.temperature = T_avg
materials_list.append(UO2)

Buffer = openmc.Material(name='Buffer')
Buffer.add_element('C', 1)
Buffer.set_density('g/cm3', 1.0)
Buffer.temperature = T_avg
#Buffer.add_s_alpha_beta('c_Graphite')
materials_list.append(Buffer)

PyC = openmc.Material(name='PyC')
PyC.add_element('C', 1) #pyrolitic carbon
PyC.set_density('g/cm3', 1.9)
PyC.temperature = T_avg
materials_list.append(PyC)

SiC = openmc.Material(name='SiC')
SiC.add_element('C', 1)
SiC.add_element('Si', 1)
SiC.set_density('g/cm3', 3.2)
SiC.temperature = T_avg
materials_list.append(SiC)

#Monolith
graphite_compact = openmc.Material(name='Graphite Compact')
graphite_compact.add_element('C', 1)
graphite_compact.set_density('g/cm3', 1.74)
graphite_compact.temperature = Tmod
materials_list.append(graphite_compact)

graphite = openmc.Material(name='Graphite')
graphite.add_element('C', 1)
graphite.set_density('g/cm3', 1.74)
graphite.temperature = Tmod# _avg
graphite.add_s_alpha_beta('c_Graphite') #for crystalline graphite;;
materials_list.append(graphite)

graphite_low = openmc.Material(name='Low-Density Graphite')
graphite_low.add_element('C', 1)
graphite_low.set_density('g/cm3', 1.41)
graphite_low.temperature = T_avg
graphite_low.add_s_alpha_beta('c_Graphite') #for crystalline graphite;;
materials_list.append(graphite_low)

# Stainless steel 316H:
ss316h = openmc.Material(name="SS316H vessel")

steel_weight_fractions = {
    "Fe": 0.6690,
    "Cr": 0.1700,
    "Ni": 0.1200,
    "Mo": 0.0250,
    "Mn": 0.0100,
    "Si": 0.0050,
    "C":  0.0007,
    "P":  0.0002,
    "S":  0.0001,
}

for element, fraction in steel_weight_fractions.items():
    ss316h.add_element(element, fraction, percent_type="wo")

ss316h.set_density("g/cm3", 8.0)
ss316h.temperature = T_avg

# ET-10 reflector
reflector_graphite = openmc.Material(name="ET-10 graphite reflector")
reflector_graphite.add_element("C", 1.0)
reflector_graphite.set_density("g/cm3", 1.75)
reflector_graphite.temperature = Tref
reflector_graphite.add_s_alpha_beta("c_Graphite")

materials_list.extend([ss316h, reflector_graphite])

B4C = openmc.Material(name="B4C")
B4C.add_nuclide("B10", 4)
B4C.add_element("C", 1)
B4C.set_density("g/cm3", 2.52)
B4C.temperature = T_avg
materials_list.append(B4C)

Helium = openmc.Material(name="Helium")
Helium.add_element("He", 1)
Helium.set_density("g/cm3", 0.0001786)
Helium.temperature = T_avg
materials_list.append(Helium)

#FLiBe

FLiBe = openmc.Material(name="FLiBe")
for isotope, number_density in {
    "Li6": 4.38333e-7,
    "Li7": 2.40010e-2,
    "Be9": 1.20001e-2,
    "F19": 4.80084e-2}.items():
    FLiBe.add_nuclide(isotope, number_density)
FLiBe.set_density("sum") 
FLiBe.temperature = Tcool
materials_list.append(FLiBe)
import json

with open('volume_fraction_dict.json', 'r') as f:
    volume_fractions = json.load(f)

triso_homog = openmc.Material.mix_materials([UO2,Buffer,PyC,SiC,PyC], volume_fractions, 'vo',name='TRISO homog')

pebble_homog_shell = openmc.Material.mix_materials([triso_homog,graphite_compact],[0.3,0.7],'vo',name='Homogenized Pebble')
pebble_homog_shell.temperature = Tfuel

materials_list.append(pebble_homog_shell)


def set_temperatures(Tfuel=T_avg, Tmod=T_avg, Tcool=T_avg, Tref=T_avg):
    """Set material temperatures [K] in place for temperature-coefficient runs.

    Tfuel : fuel region of the pebble (homogenized shell, TRISO layers, matrix)
    Tmod  : pebble graphite (inner core and outer shell) and the graphite
            that fills the in-bed rod channels in the ARO state
    Tcool : FLiBe (temperature only; density stays fixed)
    Tref  : ET-10 radial reflector and the ex-core rod channels in ARO
    Vessel, B4C and helium stay at T_avg.
    """
    for mat in (pebble_homog_shell, UO2, Buffer, PyC, SiC, graphite_compact):
        mat.temperature = Tfuel
    for mat in (graphite, graphite_low):
        mat.temperature = Tmod
    reflector_graphite.temperature = Tref
    FLiBe.temperature = Tcool


set_temperatures(Tfuel, Tmod, Tcool, Tref)