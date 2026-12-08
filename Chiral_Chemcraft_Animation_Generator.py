from Hessian_Toolbox import Hessian
import os


############################# Operational Code ################################

modes=[8,9]
filename = 'benzene_Zindo_Vib.hess'
common_name, file_type = filename.split('.')


Hess = Hessian(filename)

Chiral_dict = Hess.Chiral_Hessian_gen(*modes)
times=Chiral_dict['vibrational_frequencies']
Qs=Chiral_dict['normal_modes']  


dir_name=common_name+"_Chiral_Animation"
for mode in modes:
    dir_name=dir_name+f"_{mode}"
    

if not os.path.isdir(dir_name):
    os.makedirs(dir_name)

for idx, time in enumerate(times):
    Q = Qs[:,idx]
    
    Hess.write_xyz(os.path.join(dir_name,f"{time}"+'_fs'), Hess.Q_to_geom(Q))