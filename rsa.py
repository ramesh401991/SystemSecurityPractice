#!/usr/bin/env python3

# Based on code by Giovanni Camurati

# This example resuses a lot of code from https://github.com/arvearve/crypto
# But it implements a better attack

import statistics
import time
from matplotlib import pyplot as plt
import numpy as np
import math
import copy
import random

# Utils from
# https://github.com/arvearve/crypto/blob/master/Python_RSA_Impl/rsa.py
# https://github.com/arvearve/crypto/blob/master/Attack/output/2ms_sleep_33bit_key/data.csv


def nPrime(n):
    """ Calculates r^{-1} and n' as used in Montgomery exponentiation"""
    # n is a k-bit number.
    # r should be 2^k
    k = math.floor(math.log2(int(n))) + 1
    r = int(math.pow(2, k))
    rInverse = ModInverse(r, n)
    nPrime = (r * rInverse - 1) // n
    return (r, nPrime)


def ModInverse(a, n):
    """ Calculates the modular inverse of a mod n.
        http://www.wikiwand.com/en/Extended_Euclidean_algorithm#/Modular_integers
    """
    (t, new_t, r, new_r) = 0, 1, int(n), int(a)
    while new_r != 0:
        quotient = r//new_r
        (t, new_t) = (new_t, t - quotient * new_t)
        (r, new_r) = (new_r, r - quotient * new_r)
    if r > 1:
        raise ArithmeticError(
            "ERROR: %d is not invertible modulo %d. \n r was: %d, new_r was %d " % (a, n, r, new_r))
    if t < 0:
        t = t + n
    return t


def simMongomeryProduct(a, b, nprime, r, n):
    """Perform a modular multiplication in Montgomery space."""
    t = a * b
    m = t * nprime % r
    u = (t + m*n)//r
    return (u-n, True) if (u >= n) else (u, False) 


def ModExp(m, d, n):
    """Montgomery binary exponentiation; computes m^d mod n, where d is expressed a list of bits"""
    if n % 2 != 1:
        raise ValueError("N must be odd!")

    # transform into Montgomery space
    (r, nprime) = nPrime(n)
    M_bar = (m * r) % n
    x_bar = 1 * r % n

    # perform exponentiation
    for d_i in d:
        x_bar, _ = simMongomeryProduct(x_bar, x_bar, nprime, r, n)
        if d_i == 1:
            x_bar, _ = simMongomeryProduct(M_bar, x_bar, nprime, r, n)
    
    # transform back into Z_n
    x, _ = simMongomeryProduct(x_bar, 1, nprime, r, n)

    return x


def isSlow(m, d, n, check_at_end=True):
    """Was the last squaring step of the Montgomery binary exponentiation to the d-th power slow, i.e., did it contain a reduction?
    
    If check_at_end=False, checks if the NEXT square after completing the exponentiation would be slow.
    """
    if n % 2 != 1:
        raise ValueError("N must be odd!")

    # transform into Montgomery space
    (r, nprime) = nPrime(n)
    M_bar = (m * r) % n
    x_bar = 1 * r % n

    # perform exponentiation
    for d_i in d:
        x_bar, _ = simMongomeryProduct(x_bar, x_bar, nprime, r, n)
        if d_i == 1:
            x_bar, _ = simMongomeryProduct(M_bar, x_bar, nprime, r, n)

    # Check if the next square operation would be slow
    x_bar, slow = simMongomeryProduct(x_bar, x_bar, nprime, r, n)
    return slow

def create_test_exponent_bits(guessed_bits: list[int], max_length: int = 64) -> list[int]:
    """
    Creates the test exponent as a list of bits by combining guessed bits 
    with a trailing block of '1's.

    The structure is: [guessed_bits] + [remaining bits as all 1s]
    """
    
    num_found = len(guessed_bits)
    
    # 1. Calculate the number of unknown bits remaining
    unknown_bits = max_length - num_found
    
    if unknown_bits < 0:
        raise ValueError("Guessed bits exceed max key length.")
        
    # 2. Create the block of trailing '1's
    # This is a list containing 'unknown_bits' number of 1s
    trailing_ones = [1] * unknown_bits
    
    # 3. Combine the guessed bits and the trailing ones
    # The result is a new list of exactly max_length bits
    d_test_bits = guessed_bits + trailing_ones
    
    return d_test_bits

print("Loading")

messages = []
signatures = []
timings = []
with open('./data.csv', 'r') as f:
    _ = f.readline()  # Ignore first line (which is a column description)
    n, e = f.readline().split(',')  # read in public key
    n = int(n)
    e = int(e)
    _ = f.readline()  # ignore third line (which is a column description)
    for line in f:
        m, s, t = [int(x) for x in line.split(',')]
        messages.append(m)
        signatures.append(s)
        timings.append(t)

# Attack code by GC
print("Attacking")

Ntraces = 739
messages = messages[:Ntraces]
signatures = signatures[:Ntraces]
timings = timings[:Ntraces]


def test(keyguess):
    found = True
    for m, s in zip(messages[0:10], signatures[0:10]):
        if (s != ModExp(m, keyguess, n)):
            found = False
    return found


# bits of the key we guessed so far -- assume first bit is 1
guessed_key = [1]
maxbits = 31  # We need 31 more bits (total 32) before final brute-force
found = False
while (maxbits > 0 and not found):
    print("bit %d" % (len(guessed_key)))

    # define buckets for message timing depending on the guessed bit and whether the last Montgomery step was slow or fast

    M1 = [] # guessed 1, slow
    M2 = [] # guessed 1, fast
    M3 = [] # guessed 0, slow
    M4 = [] # guessed 0, fast

    for m, t in zip(messages, timings):
        # Sort t into one of the four buckets based on simulation
        #d = create_test_exponent_bits(guessed_key + [1],64)
        if isSlow(m,guessed_key + [1],n):
            M1.append(m)
        else:
            M2.append(m)

        if isSlow(m,guessed_key + [0],n):
            M3.append(m)
        else:
            M4.append(m)

    T1 = [dict(zip(messages, timings))[msg] for msg in M1]
    T2 = [dict(zip(messages, timings))[msg] for msg in M2]
    T3 = [dict(zip(messages, timings))[msg] for msg in M3]
    T4 = [dict(zip(messages, timings))[msg] for msg in M4]

    avt_T1 = statistics.mean(T1)
    avg_T2 = statistics.mean(T2)
    avg_T3 = statistics.mean(T3)
    avg_T4 = statistics.mean(T4)

    if(avt_T1 - avg_T2 > avg_T3 -avg_T4):
        guessed_key = guessed_key + [1]
    else:
        guessed_key = guessed_key + [0]

    # Uncomment for an example histogram plot

    # if i == 27:  # 1
    #     plt.subplot(2, 2, 1)
    #     plt.hist(M2, bins=20, label="M2")
    #     plt.hist(M1, bins=20, label="M1")
    #     plt.axvline(x=np.average(M2), color='b', label="avg(T2)")
    #     plt.axvline(x=np.average(M1), color='orange', label="avg(T1)")
    #     plt.title("sim 1 real 1")
    #     plt.legend()
    #     plt.subplot(2, 2, 2)
    #     plt.hist(M4, bins=20, label="M4")
    #     plt.hist(M3, bins=20, label="M3")
    #     plt.axvline(x=np.average(M3), color='b', label="avg(T3)")
    #     plt.axvline(x=np.average(M4), color='orange', label="avg(T4)")
    #     plt.title("sim 0 real 1")
    #     plt.legend()
    #     plt.show()

    # elif i == 26:  # 0
    #     plt.subplot(2, 2, 3)
    #     plt.hist(M2, bins=20, label="M2")
    #     plt.hist(M1, bins=20, label="M1")
    #     plt.axvline(x=np.average(M2), color='b', label="avg(T2)")
    #     plt.axvline(x=np.average(M1), color='orange', label="avg(T1)")
    #     plt.title("sim 1 real 0")
    #     plt.legend()
    #     plt.subplot(2, 2, 4)
    #     plt.hist(M4, bins=20, label="M4")
    #     plt.hist(M3, bins=20, label="M3")
    #     plt.axvline(x=np.average(M3), color='b', label="avg(T3)")
    #     plt.axvline(x=np.average(M4), color='orange', label="avg(T4)")
    #     plt.title("sim 0 real 0")
    #     plt.legend()
    # i += 1

    print(guessed_key)
    print("")

    maxbits -= 1

# The check on the last bit of the key is not followed by another iteration
# with a square, so we cannot attack it...
# We can just bruteforce the last bit.
if (test(guessed_key+[1])):
    guessed_key.append(1)
    found = True
    print("Found!")
elif (test(guessed_key+[0])):
    guessed_key.append(0)
    found = True
    print("Found!")

knownkey = [1, 1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0, 1, 0, 1,
            1, 1, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1]
print("recovered d = ", guessed_key)
print("known     d = ", knownkey)
print()

# Note: this code attacks the square step, and it is successful with 739 timings
# The original code in https://github.com/arvearve/crypto attacks the multiply
# step, if you try running it with 739 timings it does not converge
