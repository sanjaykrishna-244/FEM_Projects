from numpy import pi as pi

# __ CROSS-SECTION DEFINTIONS _________
# __ Rectangular cross-section __
class Rectangle:
    def __init__(self, width = 0.01, thickness = 0.01):
        self.width = width
        self.thickness = thickness
        self.A = thickness * width
        self.Izz = (width) * (thickness ** 3.0) / 12.0
        self.Iyy = (width ** 3.0) * (thickness) / 12.0

# __ Circular cross-section __
class Circle:
    def __init__(self, radius = 0.01):
        self.radius = radius
        self.A = pi * (radius ** 2.0)
        self.Izz = pi * (radius ** 4.0) / 4.0

# __ Hollow Circular cross-section __
class HollowCircle:
    def __init__(self, outerradius = 0.01, innerradius = 0.001):
        self.outerradius = outerradius
        self.innerradius = innerradius
        self.A = pi * ((self.outerradius ** 2.0) - (self.innerradius ** 2.0))
        self.Izz = (pi / 4.0) * ((self.outerradius ** 4.0) - (self.innerradius ** 4.0))

# __ Custom cross-section __
class Custom:
    def __init__(self, A = 0.01, Izz = 1e-6):
        self.A = A
        self.Izz = Izz