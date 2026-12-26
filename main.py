import sys, tkinter as tk
from pathlib import Path
from studio import launch
root=tk.Tk()
icon=Path(__file__).parent/'build-assets/pfr.ico'
if sys.platform=='win32' and icon.exists():
    root.iconbitmap(default=str(icon))
run=launch(root)
if '--smoke-test' in sys.argv:
    from studio import solve,fields,example,kinetics
    solve({k:v[0] if isinstance(v,list) else v for k,v in fields.items()},example,kinetics)
    run()
    root.update()
    root.destroy()
else:
    root.mainloop()
