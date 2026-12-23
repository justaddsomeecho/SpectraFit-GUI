"""Render a two-Gaussian fit as a multi-resolution Windows icon."""
from math import exp
from pathlib import Path
from PIL import Image, ImageDraw


def render(size):
    n = 1024
    image = Image.new("RGBA", (n,n))
    draw = ImageDraw.Draw(image)
    ink = "#102943"
    draw.rounded_rectangle((12,12,1011,1011), radius=215, fill="#F5FAFF",
                           outline="#91ACBF", width=max(14,round(680/size)))
    def peak(x, center, width, height):
        return height*exp(-.5*((x-center)/width)**2)
    xs = range(108,917)
    a = [peak(x,375,87,570) for x in xs]
    b = [peak(x,684,92,357) for x in xs]
    baseline = 794
    for heights,color in [(a,"#6DD1CF"),(b,"#FFB481")]:
        path = [(x,baseline-h) for x,h in zip(xs,heights)]
        draw.polygon(path+[(916,baseline),(108,baseline)],fill=color)
    fit = [(x,baseline-h-k) for x,h,k in zip(xs,a,b)]
    thickness = max(43,round(1380/size))
    for x,y in fit:
        r = thickness/2
        draw.ellipse((x-r,y-r,x+r,y+r),fill=ink)
    if size>=40:
        for i in range(34,len(fit)-15,68):
            x,y = fit[i]
            y += (i%7-3)*6
            draw.ellipse((x-21,y-21,x+21,y+21),fill="#FFFFFF",outline=ink,width=8)
    return image.resize((size,size),Image.Resampling.LANCZOS)


if __name__=="__main__":
    icons = [render(n) for n in (256,128,96,64,48,40,32,24,20,16)]
    icons[0].save(Path(__file__).with_name("SpectraFit.ico"),sizes=[im.size for im in icons],
                  append_images=icons[1:])
