PifC = lambda A,B: (A**2+B**2)**0.5

class point:
    def __init__(self,x,y,z=0):
        self.x,self.y,self.z = x,y,z
        self.tupl = (x, y, z)
    def __add__(self, other):
        if isinstance(other,vect):
            return(point(self.x+other.x,self.y+other.y,self.z+other.z))
    def __iadd__(self, other):
        return(self.__add__(other))
    def vect(self,b):
        return(vect(b.x-self.x,b.y-self.y,b.z-self.z))
    def __str__(self):
        return(f'({self.x}, {self.y}, {self.z})')
    def copy(self):
        return(point(self.x,self.y,self.z))
    def len_to(self,other):
        if isinstance(other,point):
            l = self.vect(other).l
        elif isinstance(other,vect):
            l = (self.vect(zero_point)&other).l/other.l
        return(l)
    def proect_x(self):
        return(point(0,self.y,self.z))
    def proect_y(self):
        return(point(self.x,0,self.z))
    def proect_z(self):
        return(point(self.x,self.y,0))

zero_point = point(0,0,0)
class vect:
    def __init__(self,x,y,z=0):
        self.x,self.y,self.z = x,y,z
        self.l = (x**2+y**2+z**2)**0.5
        self.tupl = (x,y,z)
    def __add__(self, other):
        return(vect(self.x+other.x,self.y+other.y,self.z+other.z))
    def __neg__(self):
        return(vect(-self.x,-self.y,-self.z))
    def __sub__(self, other):
        return(self+(-other))
    def __mul__(self, other):
        if isinstance(other,(int,float)):
            return(vect(self.x*other,self.y*other,self.z*other))
    def __truediv__(self, other):
        if isinstance(other,(int,float)) and other != 0:
            return(vect(self.x/other,self.y/other,self.z/other))
        elif other == 0:
            return(vect(0,0,0))
    def __abs__(self):
        return(self.l)
    def __and__(self, other):
        x = self.y*other.z-self.z*other.y
        y = self.z*other.x-self.x*other.z
        z = self.x*other.y-self.y*other.x
        return(vect(x,y,z))
    def __matmul__(self, other):
        print('Eee')
    def scalar(self,other):
        return(self.x*other.x+self.y*other.y+self.z*other.z)
    def collinear(self,l,reverse=False):
        k = l/self.l
        if reverse:
            k = -k
        return(vect(self.x*k,self.y*k,self.z*k))
    def proection(self,vector):
        le = self.scalar(vector)/vector.l
        newvect = vector.collinear(le)
        return(newvect)
    def __str__(self):
        return(f'({self.x}, {self.y}, {self.z})')
    def copy(self):
        return(vect(self.x,self.y,self.z))
    def proect_x(self):
        return(vect(0,self.y,self.z))
    def proect_y(self):
        return(vect(self.x,0,self.z))
    def proect_z(self):
        return(vect(self.x,self.y,0))
    def proection_surf(self,vect_norm):
        return(self-self.proection(vect_norm))
zero_vect = vect(0,0,0)
class Substance:
    def __init__(self,name,dicti):
        self.name=name
        self.all_attributes_names = []
        for attribute in dicti.keys():
            setattr(self, attribute, dicti[attribute])
            self.all_attributes_names.append(attribute)
    def attrs(self):
        return (self.all_attributes_names)

class Constants:
    def __init__(self):
        substances = {'air':{'plotnost':1.225,'vazkost':0.0000178}}
        self.g = vect(0,-9.81523,0)
        self.pi = 3.14159265358979323846264338327950288419716939937510
        self.factorials_list = [1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600, 6227020800, 87178291200, 1307674368000, 20922789888000, 355687428096000, 6402373705728000, 121645100408832000, 2432902008176640000, 51090942171709440000, 1124000727777607680000, 25852016738884976640000, 620448401733239439360000, 15511210043330985984000000, 403291461126605635584000000, 10888869450418352160768000000, 304888344611713860501504000000, 8841761993739701954543616000000, 265252859812191058636308480000000]
        for substance in substances.keys():
            setattr(self,substance,Substance(substance,substances[substance]))
    def Factorial(self,n):
        if n > len(self.factorials_list) and n > 0:
            for i in range(len(self.factorials_list),n+1):
                self.factorials_list.append(self.factorials_list[i-1]*(i+1))
        return(self.factorials_list[n-1])
Consts = Constants()

class Functions:
    def F_Magn(self, v0:vect, spin:vect, r_plotn:(int,float) = Consts.air.plotnost):
        return(-spin&v0*r_plotn)
    def F_Magn_real(self, v0:vect, spin:vect, r_plotn:(int,float) = Consts.air.plotnost):
        if abs(v0) < 0.001 or abs(spin) < 0.001:
            return zero_vect
        S_param = (abs(spin) * ball.R) / abs(v0)
        CL = 1.55 * S_param / (1.0 + 2.5 * S_param)
        if CL > 0.5:
            CL = 0.5
        cross = spin & v0
        if abs(cross) < 0.0001:
            return (zero_vect)
        res = cross.collinear(1)* 0.5 * CL * r_plotn * ball.s * (abs(v0) ** 2)
        return(res)
Phis_Funcs = Functions()

class Kinematick:
    def __init__(self,gradation:dict,**kwargs):
        self.keys_list = list(gradation[key] for key in sorted(gradation.keys()))
        kv_keys = kwargs.keys()
        self.l = len(self.keys_list)
        for _key in range(self.l):
            key = self.keys_list[_key]
            if key in kv_keys:
                value = kwargs[key]
            elif _key == 0:
                value = zero_point
            else:
                value = zero_vect
            setattr(self,key,[value,value.copy()])
        self.t = 0

    def keys(self,reverse=False):
        return(self.keys_list[::(-1)**(reverse)])#
    def __str__(self):
        s = ''
        for key in self.keys_list:
            atr = getattr(self,key)
            s += f'{key}:{type(atr[1]).__name__}{atr[1]}, '
        return(s[:-2:])
    def update(self,dt,dop=None):
        self.t += dt
        for levels in range(self.l):
            d = dt
            name = self.keys_list[levels]
            arg = getattr(self,name)
            for integ in range(1,self.l-levels):
                arg += getattr(self,self.keys_list[levels+integ])*d/Consts.Factorial(integ)
                d*=dt
            setattr(self,name,arg)

def take_point():
    import pygame
    l = lambda a,b:((a[0]-b[0])**2+(a[1]-b[1])**2)**0.5
    clock = pygame.time.Clock()
    k,T = 25,0
    p_cent = (k*10,k*10)
    screen = pygame.display.set_mode((20*k,20*k))
    screen.fill((0,0,0))
    pygame.draw.circle(screen,(255,255,255),(10*k,10*k),10*k)
    A = (-9,-7,-5,-3,-1,0,1,3,5,7,9)
    for pos in list(((10+i)*k,(10+p)*k) for i in A for p in A): #[(k,2*k),(3*k,2*k),(2*k,2*k),(2*k,3*k),(2*k,k)]
        if l(pos,p_cent)<10*k:
            pygame.draw.circle(screen,(0,255,0),pos,k//5)
    pygame.display.flip()
    still,dop = True,True
    while still:
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                dop = False
        mouse = pygame.mouse
        pos,pres = mouse.get_pos(),mouse.get_pressed()
        tulp = (round(pos[0]/p_cent[0]-1,4),-round(pos[1]/p_cent[1]-1,4))
        if T==0:
            print(tulp)
        still = dop and not(l(pos,p_cent)<k*10 and pres[0])
        T = (T+1)%50
        clock.tick(100)
    for i in range(k*10,0,-1):
        pygame.draw.circle(screen, (0,0,0), p_cent, i,1)
        pygame.display.flip()
        clock.tick(k*20)
    if l(tulp,(0,0)) > 1:
        tulp = (0,0)
    pygame.quit()
    return(tulp)
kick_line = lambda tulp:point(-(1-tulp[0]**2-tulp[1]**2)**0.5,tulp[1],-tulp[0]).vect(point(0,0,0))

def take_vect(vect0):
    import pygame
    l = lambda a, b: ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2) ** 0.5
    clock = pygame.time.Clock()
    k, T = 25, 0
    p_cent = (k * 10, k * 10)
    screen = pygame.display.set_mode((20 * k, 20 * k))
    screen.fill((0, 0, 0))

def point_color(pos_poin,v_poin):
    if pos_poin.y > 0.75 and v_poin.y >= 0.5:# and pos_poin.y <= 1.75
        new_color = 'c'
    elif pos_poin.y > 0 and pos_poin.y <= 0.75 and v_poin.y >= 0.5:
        new_color = 'm'
    elif pos_poin.y > 0.75 and pos_poin.y <= 1.75 and v_poin.y <= -0.5:
        new_color = 'y'
    elif pos_poin.y > 0.01 and pos_poin.y <= 0.75 and v_poin.y <= -0.5:
        new_color = 'g'
    elif pos_poin.y <= 0.01 and pos_poin.y > -0.01:
        new_color = 'b'
    else:
        new_color = 'r'
    return(new_color)

import matplotlib.pyplot as pl
class pointmass:
    def __init__(self,x0=0,y0=0,z0=0):
        self.p0 = point(x0,y0,z0)
        self.X = []
        self.Y = []
        self.Z = []
        self.ret = [self.X,self.Y,self.Z]
        self.points = []
    def add(self,other):
        if isinstance(other, point):
            self.X.append(other.x+self.p0.x)
            self.Y.append(other.y+self.p0.y)
            self.Z.append(other.z+self.p0.z)
            self.points.append(other)
    def __iadd__(self, other):
        self.add(other)
        return(self)

Colors = ['g','m','c','k','r','b']

class Visual3D:
    def __init__(self,name:str|None = 'Viev 3D'):
        self.fig = pl.figure()
        self.vis = pl.axes(projection ='3d')
        self.name = name
        self.n = 0
        self.vis.set_title(self.name)
    def draw(self,xyz,color:str|None = None):
        if color == None:
            color = Colors[self.n%len(Colors)]
        self.n += 1
        self.vis.plot3D(xyz[0],xyz[2],xyz[1], color)
    def draw_list(self,mas):
        for part in mas:
            self.draw(part[0].ret,part[1])
    def labels(self,x=None,y=None,z=None):
        if x != None:
            self.vis.xlabel()
        if y != None:
            self.vis.ylabel(y)
        if z != None:
            self.vis.zlabel(z)
class Ball:
    def __init__(self,M=0.45,R=0.11):
        self.M,self.R = M,R
        self.D = 2*self.R
        l = Consts.pi*self.R
        self.l = l*2
        self.s = l*self.R
        self.S_pov = Consts.pi*self.D**2
        self.V = self.S_pov*R/3
        self.r = self.M/self.V

    def traectory(self,poin, v_kick, p0=point(0, 0, 0)):
        parts_list = []
        p = p0
        # print('Start')
        # graph_colors = ['g','y','r','m','c','b']
        mas = pointmass(0, self.R, 0)
        kikc_vect = kick_line(poin)
        # spin = vect(3,0,0)
        v = v_kick.proection(kikc_vect)
        spin = -(v_kick - v) & kikc_vect * self.R
        # dop_a = lambda v,a,spin: F_magn(v,spin)/self.R
        col_now = point_color(p, v)
        dt = 0.001
        t = 0
        otsk = 0
        k_mnoz = 1
        every_sec = pointmass(0, self.R, 0)
        while p.y >= 0.0005 or (abs(v) >= 0.001 and otsk <= 0):
            if k_mnoz == 1:
                col_poin = point_color(p, v)
                if col_now == col_poin:
                    mas.add(p)
                else:
                    mas.add(p)
                    parts_list.append((mas, col_now))
                    col_now = col_poin
                    mas = pointmass(0, self.R, 0)
                    mas.add(p)
            da = (Consts.g + Phis_Funcs.F_Magn(v, spin) / self.M) * dt * k_mnoz * 0.5
            v += da
            p += v * dt * k_mnoz
            v += da
            if (t + dt * k_mnoz) // 0.25 != t // 0.25:
                every_sec.add(p)
            t += dt * k_mnoz
            if (p + v * dt * k_mnoz).y < 0:
                k_mnoz *= 0.1
            if p.y <= 0.0005:
                if p.y < 0:
                    p.y = 0
                if abs(v.x) <= 0.005:
                    v.x = 0
                if abs(v.y) <= 0.005:
                    v.y = 0
                if abs(v.z) <= 0.005:
                    v.z = 0
                if v.y < 0:
                    # if mas[poin_color(p,v)]
                    v = vect(v.x, -v.y, v.z) * 0.8
                    otsk += 1
                    # print(otsk)
                k_mnoz = 1
        parts_list.append((mas, col_now))
        parts_list.append((every_sec, 'o'))
        dr = -p.vect(zero_point)
        dl = dr.l
        otkl = (dl,0,0,0)
        for point_mases in parts_list:
            for points in point_mases[0].points:
                otkl = (dl,max(otkl[1],points.proect_y().len_to(dr)),max(otkl[2],points.y),max(otkl[3],points.len_to(dr)))
        return (parts_list,dr,otkl)

Show = Visual3D()
ball = Ball()
#'''
#v0 = vect()
poin = take_point()
#poin = (0,-0.4)
shot_vect = kick_line((0, 0.375*poin[1]-0.125))
v_min,v_max = 10,15
for i in range(v_min,v_max+1,max(int((v_max-v_min)/10),1)):
    kick = shot_vect.collinear(i)
    traect = ball.traectory(poin,kick)
    Show.draw_list(traect[0])
    print(traect[2])

pl.show()