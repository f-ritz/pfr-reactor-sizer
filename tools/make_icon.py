from pathlib import Path
from PIL import Image, ImageDraw

size=256
im=Image.new("RGBA",(size,size),(0,0,0,0))
d=ImageDraw.Draw(im)
d.rounded_rectangle((9,9,247,247),radius=46,fill="#18384f")
d.line([(28,66),(190,66),(190,128),(66,128),(66,190),(228,190)],fill="#53d6cc",width=23,joint="curve")
d.polygon([(203,164),(240,190),(203,216)],fill="white")
Path("build-assets").mkdir(exist_ok=True)
im.save("build-assets/pfr.ico")
