#!/usr/bin/env python3
#
# Based on code by Giovanni Camurati

import numpy as np
from matplotlib import pyplot as plt
from scipy.stats import pearsonr


# Utils
sbox=(
0x63,0x7c,0x77,0x7b,0xf2,0x6b,0x6f,0xc5,0x30,0x01,0x67,0x2b,0xfe,0xd7,0xab,0x76,
0xca,0x82,0xc9,0x7d,0xfa,0x59,0x47,0xf0,0xad,0xd4,0xa2,0xaf,0x9c,0xa4,0x72,0xc0,
0xb7,0xfd,0x93,0x26,0x36,0x3f,0xf7,0xcc,0x34,0xa5,0xe5,0xf1,0x71,0xd8,0x31,0x15,
0x04,0xc7,0x23,0xc3,0x18,0x96,0x05,0x9a,0x07,0x12,0x80,0xe2,0xeb,0x27,0xb2,0x75,
0x09,0x83,0x2c,0x1a,0x1b,0x6e,0x5a,0xa0,0x52,0x3b,0xd6,0xb3,0x29,0xe3,0x2f,0x84,
0x53,0xd1,0x00,0xed,0x20,0xfc,0xb1,0x5b,0x6a,0xcb,0xbe,0x39,0x4a,0x4c,0x58,0xcf,
0xd0,0xef,0xaa,0xfb,0x43,0x4d,0x33,0x85,0x45,0xf9,0x02,0x7f,0x50,0x3c,0x9f,0xa8,
0x51,0xa3,0x40,0x8f,0x92,0x9d,0x38,0xf5,0xbc,0xb6,0xda,0x21,0x10,0xff,0xf3,0xd2,
0xcd,0x0c,0x13,0xec,0x5f,0x97,0x44,0x17,0xc4,0xa7,0x7e,0x3d,0x64,0x5d,0x19,0x73,
0x60,0x81,0x4f,0xdc,0x22,0x2a,0x90,0x88,0x46,0xee,0xb8,0x14,0xde,0x5e,0x0b,0xdb,
0xe0,0x32,0x3a,0x0a,0x49,0x06,0x24,0x5c,0xc2,0xd3,0xac,0x62,0x91,0x95,0xe4,0x79,
0xe7,0xc8,0x37,0x6d,0x8d,0xd5,0x4e,0xa9,0x6c,0x56,0xf4,0xea,0x65,0x7a,0xae,0x08,
0xba,0x78,0x25,0x2e,0x1c,0xa6,0xb4,0xc6,0xe8,0xdd,0x74,0x1f,0x4b,0xbd,0x8b,0x8a,
0x70,0x3e,0xb5,0x66,0x48,0x03,0xf6,0x0e,0x61,0x35,0x57,0xb9,0x86,0xc1,0x1d,0x9e,
0xe1,0xf8,0x98,0x11,0x69,0xd9,0x8e,0x94,0x9b,0x1e,0x87,0xe9,0xce,0x55,0x28,0xdf,
0x8c,0xa1,0x89,0x0d,0xbf,0xe6,0x42,0x68,0x41,0x99,0x2d,0x0f,0xb0,0x54,0xbb,0x16)

# Byte -> Hamming weight lookup table
# (Python 3.10 has int.bit_count(), but many people will still be running an older version)
hw = [bin(n).count("1") for n in range(256)]

print(hw)
# A very simple correlation attack
attack_set = np.load("./attack-set.npz")

PLAINTEXTS = attack_set['PLAINTEXTS']
KEYS = attack_set['KEYS']
knownkey = KEYS[0]
TRACES = attack_set['TRACES']
print(TRACES)
Nsa = len(TRACES[0])
print(Nsa)

#TODO you might need to adapt the Ntraces value. The maximum possible value is len(TRACES)
Ntraces = 300 
# Nsa: "Number of samples"
# Nsa = len(TRACES[0])


# Without the profiling phase, we do not know the POIs,
# so we'll just work on a small window chosen by hand --
# around the first round's SubBytes.
# If you are interested, you can also try to find this automatically.
start = 1100
end = 1300
winsize = end - start

POI = []
#POI Auto calculation
for key_idx in range(16):
    print(f"Finding POI for Byte {key_idx}...")
    
    true_k = knownkey[key_idx]
    
    # This line uses the CURRENT key_idx to calculate HW
    y_values = [hw[sbox[p[key_idx] ^ true_k]] for p in PLAINTEXTS[:Ntraces]]
    
    # 2. Group traces into buckets based on their HW (0-8)
    buckets = [[] for _ in range(9)]
    for i, val in enumerate(y_values):
        buckets[val].append(TRACES[i])

    # 3. Calculate the average trace for each bucket
    # We only keep buckets that actually have traces (very important for Ntraces=35!)
    averages = [np.mean(b, axis=0) for b in buckets if len(b) > 0]

    # 4. Compute Sum of Absolute Differences (SOAD)
    # This compares every average trace against every other average trace
    num_avg = len(averages)
    soad = np.zeros(len(TRACES[0]))

    for i in range(num_avg):
        for j in range(i + 1, num_avg):
            soad += np.abs(averages[i] - averages[j])
    
    poi = np.argmax(soad)
    print(f"Byte {key_idx} leaks at sample {poi}")
    POI.append(poi)

# uncomment to show a few traces overlaid on the same graph
# plt.plot(TRACES[0][start:end])
# plt.plot(TRACES[1][start:end])
# plt.plot(TRACES[2][start:end])
# plt.plot(TRACES[3][start:end])
# plt.show()


# This array of 16 bytes contains our best guess for the value of the secret key
keyguess = np.zeros(16)

# We loop over every byte of the key and attack it
# Every key byte is attacked independently from the others
for key_idx in range(16):
    print("byte", key_idx)

    # Initialize score vector indexed by candidate key byte
    scores = np.zeros(256)
    for kguess in range(256):
        #print("guess", kguess)

        # populate vector of Hamming weights indexed by trace / plaintext
        Y = np.zeros(Ntraces)
        for i in range(Ntraces):
            p = PLAINTEXTS[i][key_idx]
            y = hw[sbox[p ^ kguess]]
            Y[i] = y

        L = TRACES[:Ntraces, POI[key_idx]]
        result = pearsonr(L,Y)

        # pearsonCofficient = np.zeros(winsize)
        # # TODO: analyze the measurements somehow
        # count = 0
        # for trace_idx in range(start,end,1):
        #     # Use NumPy slicing to get all traces at this time point instantly
        #     L = TRACES[:Ntraces, trace_idx]
            
        #     #Calculate Pearson Coefficient
        #     result = pearsonr(L,Y)
        #     pearsonCofficient[count] = abs(result.statistic)
        #     #print(abs(result.statistic))
        #     count += 1

        # print(pearsonCofficient)

        # scores[kguess] = np.max(pearsonCofficient)

        scores[kguess] = abs(result.statistic)
    

    #plt.plot(scores)
    #plt.show()

    keyguess[key_idx] = np.argmax(scores)
    print(keyguess[key_idx])


def prettyhex(x):
    return " ".join(f"{int(b):02x}" for b in x)

print()
print("Best key guess: ", prettyhex(keyguess))
print("Known key:      ", prettyhex(knownkey))
print()
