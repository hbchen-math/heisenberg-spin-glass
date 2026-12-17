"""Margin check for P143. Keep the two companion
certificates verify_fjump.py and verify_pauli.py in this directory.
"""
import verify_fjump as f
import verify_pauli as p

def run():
    original=f.R
    assert p.R is original
    def reduced(k):
        return f.r(999,1000)*original(k)
    try:
        f.R=p.R=reduced
        f.run()
        p.certify_quartic()
    finally:
        f.R=p.R=original

if __name__=='__main__':
    run()
