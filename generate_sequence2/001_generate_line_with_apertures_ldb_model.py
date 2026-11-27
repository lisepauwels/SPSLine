import shutil
import xtrack as xt
import xobjects as xo

# context = xo.ContextCpu()

# This program generates the xsuite lines including the aperture model.
# The data is obtained from the layout database. Several fixes are needed
# to patch know issues in the LDB model. These are marked with `PATCH`
# in the code below.

replace_mba_mbb_aper_with_rect = True

# Load lattice
line = xt.Line.from_json('sps.json')

# read aperture file
with open('../external/acc-models-sps/aperture_ldb/APERTURE_YETS 2025-2026.seq', 'r') as f:
    mad_aper_content = f.read()

# PATCH: remove installation with wrong location
mad_aper_content = mad_aper_content.replace(
    "install, element = VEQF.10010.A, at= -0.095;",
    "!install, element = VEQF.10010.A, at= 0e-3;")

# Load aperture markers in a dummy sequence
from cpymad.madx import Madx
mad = Madx()
mad.input('''
SPS : SEQUENCE, refer = centre,    L = 7000;
a: marker, at = 20;
endsequence;
''')
mad.input(mad_aper_content)
mad.beam()
mad.use('SPS')
line_aper = xt.Line.from_madx_sequence(mad.sequence.SPS, install_apertures=True)

# Identify the aperture markers
tt_aper = line_aper.get_table().rows['.*_aper']

# PATCH: Aperture markers with known issues
aper_blacklist = [
    'vtaf.51632.b_aper', 'vbrta.51633.a_aper', 'vbrta.51633.b_aper',
    'bgiha.51634.a_aper', 'bgiva.51674.a_aper']

# Prepare insertions
env = line.env
insertions = []
for nn in tt_aper.name:
    if nn in aper_blacklist:
        continue

    elem = line_aper.get(nn).copy()

    # PATCH: Replace MBA and MBB apertures with rectangular ones (closer to reality)
    # NB: the aperture in LDB are still the aperture without compressions
    # real apertures are smaller
    if replace_mba_mbb_aper_with_rect:
        if nn.startswith('veba') or nn.startswith('vebb'):
            assert isinstance(elem, xt.LimitEllipse)
            new_elem = xt.LimitRect(min_x=-elem.a, max_x=elem.a,
                                    min_y=-elem.b, max_y=elem.b)
            elem = new_elem

    env.elements[nn] = elem
    insertions.append(env.place(nn, at=tt_aper['s', nn]))

# PATCH: Shorten all pipes by 1 mm to avoid overlaps (to be removed when
# the LDB model is fixed)
# some pipes have also a c, to be refined.
for ins in insertions:
    if ins.name.endswith('.a_aper'):
        ins.at += 0.6e-3
    if ins.name.endswith('.b_aper'):
        ins.at -= 0.6e-3

# Insert the apertures into the line
line.insert(insertions, s_tol=1e-6)

# Associate main quadrupole and dipole chambers with the corresponding magnets
for nn in line.element_names:
    if nn.startswith('qf.') or nn.startswith('qd.'):
        name_aper = 've' + nn + '.b_aper'
        assert name_aper in line.env.elements
        line[nn].name_associated_aperture = name_aper
    elif nn.startswith('mbb.') or nn.startswith('mba.'):
        name_aper = 've' + nn[1:] + '.b_aper'
        if nn == 'mbb.20150':
            name_aper = 'vebb.20151.b_aper' # PATCH: This aperture has a strange naming
        assert name_aper in line.env.elements
        line[nn].name_associated_aperture = name_aper

# PATCH: arc bellows miss one profile
tt = line.get_table()
insertions = []
for kk in ['b', 'c', 'd', 'v']:
    tt_patch = line.get_table().rows[f'vtt{kk}\..*\.a_aper']
    for nn in tt_patch.name:
        nn_new = nn.replace('.a_aper', '.z_aper')
        env.elements[nn_new] = line_aper.get(nn).copy()
        insertions.append(env.place(nn_new,
                                    at=nn.replace('.a_aper', '.b_aper') + '@start'))
line.insert(insertions, s_tol=1e-6)

line.to_json('sps_with_aperture.json')
# shutil.move('sps_with_aperture.json', 'acc-models-sps/xsuite/sps_with_aperture.json')

# -------------------------------------------------------------------------- #

# Inspect
line.vars.load_madx('../external/acc-models-sps/strengths/lhc_q20.str')
line.particle_ref = xt.Particles(mass0=xt.PROTON_MASS_EV, q0=1, p0c=26e9)

# aper = line.get_aperture_table(dx=1e-3, dy=1e-3,
#                                 x_range=(-0.1, 0.1), y_range=(-0.1, 0.1))

# tw = line.twiss4d(strengths=True)
# for kk in aper._col_names:
#     tw[kk] = aper[kk]

# tw.plot('x_aper_low x_aper_high y_aper_low y_aper_high', hover=True)

