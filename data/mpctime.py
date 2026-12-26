"""The Minor Planet Center's obsid hides the moment a batch was submitted, in base 62.
Worked out from the data: chars 1-3 = (year-1800)*372 + (month-1)*31 + (day-1); chars 4-6 = second of day; chars 7-8 = milliseconds."""
import datetime as D
A='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
def submitted(k):
    x=[A.index(c) for c in k[:8]]; n=x[0]*3844+x[1]*62+x[2]; s=x[3]*3844+x[4]*62+x[5]; ms=x[6]*62+x[7]
    y,r=divmod(n,372); m,d=divmod(r,31)
    assert s<86400 and ms<1000,k
    return D.datetime(1800+y,m+1,d+1)+D.timedelta(seconds=s,milliseconds=ms)
