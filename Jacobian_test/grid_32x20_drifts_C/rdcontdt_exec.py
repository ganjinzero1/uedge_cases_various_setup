import os
import numpy as np
import matplotlib.pyplot as plt
import time
from datetime import datetime

#execfile(os.environ['PYLIB']+"/plotmesh.py")
#execfile(os.environ['PYLIB']+"/plotcontour.py")
#execfile(os.environ['PYLIB']+"/plotr.py")
#execfile(os.environ['PYLIB']+"/plotvar.py")
#execfile(os.environ['PYLIB']+"/paws.py")

#exec(open(os.environ['PYLIB']+"/plotmesh.py").read())
#exec(open(os.environ['PYLIB']+"/plotcontour.py").read())
#exec(open(os.environ['PYLIB']+"/plotr.py").read())
#exec(open(os.environ['PYLIB']+"/plotvar.py").read())
#exec(open(os.environ['PYLIB']+"/paws.py").read())

starttime = datetime.fromtimestamp(time.time()).strftime("%B %d, %Y, %H:%M:%S")
try:
  exec(open('rdcontdt.py').read())
except SystemExit:
  print ('stop with .quit')
print ('this should print and go back to prompt')
endtime = datetime.fromtimestamp(time.time()).strftime("%B %d, %Y, %H:%M:%S")
print ('starting at ',starttime)
print ('end at ',endtime)

#paws()
