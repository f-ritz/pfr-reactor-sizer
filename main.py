import sys, tkinter as tk
from pathlib import Path
from pfrsizer.gui import PFRSizerApp
root=tk.Tk()
icon=Path(__file__).parent/'build-assets/pfr.ico'
if sys.platform=='win32' and icon.exists():
    root.iconbitmap(default=str(icon))
app=PFRSizerApp(root)
root.protocol('WM_DELETE_WINDOW',app.on_exit)
root.bind('<Control-Return>',lambda e:app.on_calculate())
if '--smoke-test' in sys.argv:
    root.update()
    root.destroy()
else:
    root.mainloop()
