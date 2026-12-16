
import subprocess
import os

subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.8","-nopopup","-outputFile","disc1_01.msh"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.4","-nopopup","-outputFile","disc1_02.msh"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.2","-nopopup","-outputFile","disc1_03.msh"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.1","-nopopup","-outputFile","disc1_04.msh"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.05","-nopopup","-outputFile","disc1_05.msh"], check=True)


subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.8","-nopopup","-outputFile","disc2_01.msh","-order", "2"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.4","-nopopup","-outputFile","disc2_02.msh","-order", "2"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.2","-nopopup","-outputFile","disc2_03.msh","-order", "2"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.1","-nopopup","-outputFile","disc2_04.msh","-order", "2"], check=True)
subprocess.run(["python3", "mesh_simple.py", "disc.geo","-meshSize","0.05","-nopopup","-outputFile","disc2_05.msh","-order", "2"], check=True)

