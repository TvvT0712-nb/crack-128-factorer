"""Fastest Python factorer for batches of up to 128 integers below 2^62.

Pipeline, cheapest first:
  1. Batch trial division by every prime below 30,000 at once, via a
     product/remainder tree against the primorial (Bernstein batch
     gcd): big-integer remainders in C replace per-number trial
     division.
  2. Perfect square / cube checks and a short Fermat close-factor
     probe, which dispose of prime powers and close semiprimes.
  3. Baillie-PSW primality (strong Miller-Rabin base 2 in C, then a
     strong Lucas test).  Verified correct below 2^64, which covers
     every input here (< 2^62).  Composites almost always die on the
     single base-2 pow(); primes pay one Lucas ladder instead of six
     more Miller-Rabin bases.
  4. Packed Pollard-Brent rho for the hard remainder: four composite
     moduli share one Brent walk modulo their product (CRT packing),
     so one big-integer step in C advances four walks at once.  A
     block product of differences is gcd-checked against the packed
     modulus; when a member splits, the packed modulus shrinks to the
     survivors (their residues are unchanged) and the walk continues.
     Degenerate collisions restart the survivors on the next
     polynomial.

Deterministic: fixed starts, fixed polynomial sequence on restart, no
randomness.  Single file, standard library only.
"""

import math
import os
import sys
from operator import mul

# Product of all primes below 30,000 (42,921 bits), as hex.  Parsing it
# in C is far cheaper than sieving and multiplying it out per run.
_PRIMORIAL = int("197749c2c86bbd71b490f57ddc5d88feb9e792b1f30781e95ab4ff4ffd6777feb3120f1269b0d69f88eaa09fc6e96045564b12b30429a4954446b68fc3e75233e2b0aaf5f4a9a090f8aa06abb2a4b06d86b7bcfc1b30643ec46fd4b9a4604c4f87826f18d28b8118d4840f1bb5be99f46f6e26071c14582e1f952bdf09b04d92a6bb009f27e233a7c1ea4745cf6b3e5a755ba54ce96a35e87ee535d21f2deb36c66e5db456eba25558df91a10f90c6395e49071fedd059051218ce41bfe23282ab35c00385a2d06895b56a74a52c7e79b643a8c7c3a85e8ce15e0fc081d4f507359e7debadbb4f7f44c4bd12e8d4d91d031ab23b24d17050ab25b35aa2e30479febfa3c6947e22088695b9cad797b28ade61db0b35baba06a1d3d6f1ca86b9d56e230abe91dc2a159b7fbef894c23904c09ce78edd8bd302d80f0bec0c9463855e7b1e4fc31a985289658fdb479a862bc2dbd571c44adf771291a1d158101f692105f8d005d58ec45488c37bb04575917e73d0c34c74cf5d2c1463ef7da19e5e7e1fd638ff2770ab3457716f6f0fff77e387a98411ba2ed001c99402e9e876a17201cb7c77137afd3dd9a7175181b45fa6e991d83308adb8fe67eb720a334afe060d6e0ba3cf092fa409f34f2b97466bbfb6990f4f58dc5bd879d4cef5a00588bf9b2a7ed9fbf33b3387016662789eab65542ec980426a982cc10d936ea02671d4b894edcfe48250054642c5d5cb4212918c59145ffe86acc8097729431344077749be5d43e2941e10b244251756ed041ad42b4976c7558ee9c0247749d65d1013c98f276bbaed760217e4f5921ac20da2c1ae38bd6209cf380d3ab1b0f7c4177a7486ae2780684266c165b427cd67f6a8309896eb7cdb3e813ff515fc78ff7ea92e32819bb03d3691ee04e80772f8457b4472d808841692962208f36c9ec49f9d52f69c293e5d3fce1f6209131c8cdcb7a6d836da141844da1cbee23b8316d7e6bc749cd9f05e4e034d969e75f2bdec1e69f1f1106d5611c824d4c219cf7eda6fe237526429b399671f67b7214ad949bdc16c89235d9f7790cc5f8a66a2bd98f28ebeddeeb4198b48884dd1e8aa0dde6c207bf396283b818522842ed8ede9a59a47b7cf251700a9f21037ea693229b4d12561140ef22150ab96d8040039487ede369e97803f750eb44c591b03c6402364fefcf721fc94058fda0e6a161c5b8e705f41654ba1de74812c6eb53bcdcd70740043681f6c785803b71e50bb0a24ee1d4e62f0d2033bb5348f7bff004fbbb990acbeb442dc8271d8e011b4936d9704d115454c34152a9bdf52c7d355c34d35247ef26f5a1f112945aa5b42abdcd028dfbee131ab71f679dfc6a59de7815d9257f259aff83ee0d215efa923c90390e1aa9f52405c57794b095c9a98a5028d673d0d3b10c35060d052906a70e3d83f74803cf486e897b8f4fe8f6d8f35ac5324b4672f8ed02444bc762024dccf96e3d05f1bb55fdfaa887e9077cc4a85ca8507e09f029258d608b283748b7bda1883c304e8f3458c58c9adb0375c4e5b3d4e932989a2f5d5e99560f92dbf2b75645423a1fa53bbdcde6beccc9cb6b675951082e470967d98f84f266a6eabc609cd0d31a6de1b4f170f60d024dceee569536268da95ef3406e6cf34ce093f47fd0f990c716d8b4fecc85d79eb924e7368bfc24a727526d28228b3174938604b3bf2e3ad4be92913abbbd110fb88f804eb6b9dc0d12e6443c675599636141a50ada2165f82bd135ab2249ee1f370cba9d9200cae2cf2ad5eabece5230cc351c38e68b5eca50c6c371f40b44e43e81a53aa8ef3520f63576d3b23382c10394c2723ef38c52c65bcc0059890deee37399a32e3950bc8e7c7dc75eade3a650d426d04a75fe90f959afd96924e01568e1d7a7f0446ab39d67d8e85fc5c58e671b17a101fa358d697d2c36154b787119b1ca9c492b64d98e7579345d790c05239c2c7d921b620103383cbce24f22b4ab15977cd8f8d8e8dee55c086ad6c8bd8ba9a7cd7955057dfa6fd99be88c03e050d6a0cceb99cad8fa517ecf06e3a3dfffb0474716b4e7b6da5b0f206d27a7590fe04f7e7513026448295f5edb82fb3b79bfb99185c87b43777bf93d5338f5c0e5e022fa26259f8920b23d2bc21ed33ed711b7410fc04c9dfb217139abcb7144c4bd4a8f66b199b28697dd210809af12fc64147326abcf421696b41239d507e1e69c3c84703f7bfa4c6549a711c2ed25eeef7993106df79ed8700f542a86d06df30530f49c3fe38328d18d5723fd5475027a42fad82f7c5626821aee48e8ebc22f70f92fcaf7ad6f84c08e99f0a11c019e46cbd808200b30b781e887fd47c536317a963821fab71dfd39638ab087bc8393ffac9ec2f7848d7e2bb02d03e1b3afe2bf8d85df3a0dd4cd3b1428fe006a18cfc88b14b4b5d08c5ee54e956e429beb8108ebafc4d134cd32fc83224b115d3e4ed2e74b4b6f3995a87ee3757b67686d0a5c89863c6bca5ceeef5a7d78141f73b19e655d8368adfcb8e2f709b9764b64e65c505bf1c4bf5fad8162c31c3e8c357065155f966e9f214d2bca8aaca2b2dc8730fd98b40df616b8bf94060915cdbd5570b59d09369c376ce564107716bdb42557210e4d64b6617d44d4b0928f723aa69a595f05ecae5467564ab20eff65ce14a442d54eddacb68c9d38b6576e37c96467f57cd1970c7ce291721cfa33e56337b16055416d5e090bbe53dd7db70664f45c3d285ff281ce664c7dba95c3637b7c1cf0e14c113f8a353c19ba2fd281699c04cb78ceebc46ad4e9d0e329538c095fd8aa20f43596bdfae4e8b365a20f9b527c09f5558c322f3cec8271c838f3dd18c13ff3a94a8b2c213a3497ec2332875177ffcc5cd5275138853d9283d2bd2357536e60b10941ea19f787060ce27edd9e9fe338ac70797607b98f4915414aeb1497ae46d1a97062863222e1cc8566df9f67f0d406362091368148c61e7cb2e3d0e77bedf73a8fb0cecb6442f73b8f818277b7e3b7ed36803be8444ab99ff50d6638c4ba04bef26156686cd21a95a122a2d84e903d12aa378c9ca66db4f287f6f6fc280363a0009ed8416b2d3cd40d60994d26c3a83a76ad0f706698476c8fa1c754cdf3a1b798ee52089bac9ae2f211c8a18cafd4f7d16076122efdb0204f7cb73f8af4be44710aa2ed989a383a2f259511db7a3451d7dcc9d74ebd2feab7b370c2d27fdf72d96868dc5f77002d3ed8f341bf3c2d0e2739c532f5a6e8e514765cec30698275db690e2bb54eaf2f6484e90a5ca22e797e3ff42da0d2cacb30c8892b9bf7fcd4cdefac4c230bff70dce4dd7ea9887e176761f6f5becfea82f76bed80b787c9374c1aa429f995ab57123bdf89494e3ace29d8e21b61c439ceef1f1a4d78e2eadf9785492403575b37f784f9ccd884a206cd21b32ff040a5adf7b6414722417c3401dba3a06c28f60255da0d2adea65a0cc0fb208ef8bd42c179b2e12b0de9ac651feecdc8aecda6143c8cf7f9cd7b5356e387d54eb2fdf8283667d688b2c092f2300431e480273dc06320e3b1c01f890e45fbf3c64729a7e5dc47d276d3ec8c957ccf130e243ee53f64ea5594af60091946859251ac5dcc98752238e2f6c19f97b8ae8f5118a203906909977bfaa5082abd5fc8b14453765c5c3e692df810ed239cc9033250a9d80e1deb45eccfd0633eb77eeee3078aa58e3e378a5902beafae0b128d932010ae2c3f5892126adf4ca785d99886a9216da5181a6e5a79f19fbc6d3b9f63a215ec8678a0a988cbad99a1cc95894d17ab308b5ba660271ab6f2d85ee471bfec9c6726146b66b5bc5e380fed8e991737e1be5923c57a1cd4401bbd6e447aacd77e0a9d534f4aade3077db501155f4fc693f9fe870174ca9bcb2f0d143d92e2c65a5d50fc045a5549918154b694121599235c9910406bf52c25fec32fd4fc1d14bb805047f048a7fe31f560c43347be73ddbf03631d8a2fe0165e1c9e3974c6617f6e35f66e86c1747e31a216c72207dce40d718d21965984a60b6945ae753a21bdbf23be4c061211f6b6c728c7f111e5d770594818c91edfa98dd6ef55ee19a1f3dd5e687131aa3bfecb6512238426deef8a5429d3617a78851fcf07c7a3d219406cda84e9ea683847e93ec6bc9acc46ebaefa4ea3fda62de717c7ff37d0c2541f5db830cb4db4fa66b40c47bb2c6169593f768d37f2393d00ee0ca64fc5c7710eeabd9c33c18d8fe529f0e056da6ab52dcb4ec5005f259afc7960e286d2045ba2bc706b726dd4b1813fa9407022a25c4467cd480132ed9265fd8dadf93bad51f8d9e2141ac1ab1d84e94ae3cf5eef94ce35fd9ae0c9d551a5c5788bc92e3bb547ae3a03661f8c3750b03cf901bb2a8ead1e094ab7c07c428829a98b6cb49de0be794a72242c6c27c63a30e5763f0f3eae463428f86068bc707bdba80f650c05c74ea4e0ab67e2070f85873d2a83c302e08f3a77f114d3b6ef4c6d068044d023a645680244a09a2fc62d11113cd6494d5c00ef953dd88b554c3a0593e1d0529cf714abd944b3865ec8c6269a66765064f31a6df2b7835f0ee515596cd6897bce14eef0880181d2e432c48c60800d325c37184fd2386da377d2f046a74f69fc9da10e76248440ef174582a54826528ff67f0d14961df21e2c42a12b1e11bddd68bd4dcf0a5c3fdf0f6c09909a14313d287652f0b97f28e9fca59e7f831898a77eaa07793232cbbd4536611b707592e26bada8004a4beaf95c85b9eb7e5329d142ea38a2d176f674a1564baf54098edc7cee97101eadbca27cc09cf6d38b9da029a44d5e58869d180371c62d91d72b7b6a7bdbebbe445dd3830b1fab37245205e5f6311fa8c94f4198233df31f3289d1d56155eacd4c56c6d2ef3eec5ea120b2ab7a7b36a93371c85890e7ecceb86a857971c7c397432d923beaca945d3348cf3246e5b2902f2df64434ccb050dc40d7235659f6f318f9a4ba8920f5b08852da819b489330cae6d0c55613de53566e59bda5836ce7e13ea4d23df39f74a8e3e0423d72e188e966500892ffa4ae3e5ffdfdea7ce2bd567d1ca83af8877528f20a9e5c58d478a74b271378059363184f0c35249436cf92fa25495350d54a833afa0d751ecd879b79e37af438f0b25eb5c2ab68f17686736e1a0ef246276c066122b5a866a769887d99f51298def1a39f09b9f627507754fdc8af96491c9c69ed7d4af9e991b7be721868ec58982d032fb99cc52e1b0875265ebb1345bdcf908f3c6b625538b0444b189908d3bc73f610df3e15d0dafcc87cdd34020e315e7156bd5b7b57ad1df7d280c9382534905f378544c6e90cb4f086b9cd2d4cdaca993ca6665a301f8073807980c78d28f0c24b2eeda6119f0e7c4b15ba286458dfa5c2c80959ca77bca860a8a0d6d054be92056a1314a8ac9f5aa0ce22532c2aecd95d83313d51e572a3103bc03787854b06df7213b258c01ff94246d23b6e585ef79908c2e303884407bb6961070114f236cd708c57215b8665e76576896f2e3a53a213d4c237385544ffe2b901aef03f2190da8e86e5b2e2de73cbe7cdc655766c384ca61a62d2bdcaa52e96dd8f8c82a35fcdbb97de84da12eefc57cd32884e0c38ae4377f1165faf27e82adcf78d05853f9e14a85332b450b1c527acdc530364d7c39f9149af07eb4f1f01f1ca1574418a6624e256dd06781bc1a20232c5e6d666b7e554bf1dbb6e3ca44139ee803ecfc85b24066fea144809f99e3b296662e559adc4d36229275cd6291090889c1202ce7a7e48500e114d9ec498dad7afeebc06aaab952bc2f1214d78bcf0cb3d460f61dc07deaf4041228c53e6d1df620eeb08a59edaee0f4268e5f9916f1004002e38a467ab8b7dd01fcf5cda822f6057cd817d994f60a43c2e0ce59b8e883e7229e6e2e272fdda85afc09bda808f6f0760813f58312579558a4c997a1ba934122b96100df70a87a4ff6a96dbb6b95e811b356b8cb468d2b3f1a90982e038f650b165a66ce09b9b970579eb1481c3600666318df43dafcdb22c19a81e5f3069a3c209750b1c1d486529add5f55a930abbc863f4ca5b019b5151fcd81ecfb252a6040d96b6cf0e389c3aacd89f775ca05b431f45d19374d673bd0ea6fdcf2b301d8a0af3e9df24fcd8b4aff91dd00439d274042e7c2f3502ae768d37b789f622e0b3e677b885633a0fc1b354bd62a0db59e3c179f9b093bc9e1f6a59d04fd1c63ba0eb12911b519deb2d1079af3a4e7f4ad4396d994bda3c27193c07bd84c4de5bb5507d9f1ed6ea6e446ccddf8b03e09d669fe982ac2ad14cf66ced25fc3961abbc94c56e6ca0a8533ecb762bb85c34c5e89dad55b2ddc07a8bb861891f82d01298335b78036c24378223111c211ddc378196dc091c0bb09bedad429a024832d1dfc3fb34eb2859bcd94a49f1df35f1b46ce21db8944ede3aa7c1ea0aaabf5adadd500da4d8a8c269f08895ceeed5534feaf0a945fdf15c16fa71273273011bb11ef5e4d46ff139a8f082289e7287a37ef703559036c688dbbb4f5f143e5370a79ae9b0fb6b19cb4c2f0ade223a3db1d539ffe1049aef2cec66f6f04f1ce061c134e71e22ca6fe20af9c8ec6326afbbe5bb3efb90eb27c6e61c4b225603f13987edeba022030f291a4329327043d616f81c874a0d02c215c1b0b65010c1c1d2eab0dd176c334207071c5e542a94a871d28b940713f77fe130d796981b5032e783ae6856135b70a34fe10458997bd4aa4cbd872f500e5cd7fd788c271ddade604ee789ec40b9e5b7af28d957f4d312d2a91184ea772c017a6efaaadf3f17d8bdf0f2b9d05c2df1f46af462c5bb08084be2de051f439a9029f83d9e416c0bd0e92eec395330e95b747afd29387db1a66d9916920d2915dfb9da664fa90f6d4175fb3dd14c46b11a44e53241d00b788b4caa290250b74e99cd84512161e267505046ccfb81f22f6a03e6e2af9b9de3b2422b60f48b94533642a63235961a76c53e95f500670df1f5ad82a3ba589a68ae6dbab8502c89c56a3af25c26e17c406e65eee93da0930b9cc497d5c13b23f64b32950ca13473740330c4f5b8e927faa40316d38f044bfff18e3d15de081a37246430fe23a52b3fd12bbf0b693632d11a6cc32e2f7eaf03aa60a533f37adeca51013cf6e5e323002f1778363eea5a6ae2535a9d0c1d83a6988e1a47ef1248e7ee1aad7cfd39ebfb2b87643a2bafd5caa3491d4e5fe40f1dd910269a9d9683a0735c0d94f26c1f08cdcb1e112f58778795340eaa9b44f6f3ed46c57ebd973a11bc35f51be57aeb6a4e4eabb906979e49381e67d8089a25795c6696fb50bb1dce79a39d01332f322c4a844903763b7074f01e2f10855b79f31b413b76f2ffcfbae5790593c0a04c2bddb1563d2e882a590816bf1e19eddb99cae35a627128f26cd4f02b180c18ba52720afc4d51452c177786a0c608291f5a56e1966fadc7b3181c092759d18aa785f26dd92606a2d799b1b985469aaa916d9731c7561b49357e904c8abc296c929a5e8595addfbc714e7ab6478f93e8c73434574805baf85aae3a5ca220c4fb7fca26", 16)


def _small_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


# Primes below 1,000, used to split the batch-gcd result (whose prime
# factors are all below 30,000) into individual primes.
_PRIMES_1000 = _small_primes(1000)

_gcd = math.gcd
_isqrt = math.isqrt


def _batch_small_gcds(numbers):
    """gcd(n, primorial) for every n, via a product/remainder tree."""
    if len(numbers) <= 8:
        return [_gcd(n, _PRIMORIAL) for n in numbers]
    size = 1 << (len(numbers) - 1).bit_length()
    levels = [numbers + [1] * (size - len(numbers))]
    while len(levels[-1]) > 1:
        cur = levels[-1]
        levels.append(list(map(mul, cur[0::2], cur[1::2])))
    rems = [_PRIMORIAL % levels[-1][0]]
    for lvl in range(len(levels) - 1, 0, -1):
        children = levels[lvl - 1]
        new = []
        append = new.append
        for i, r in enumerate(rems):
            append(r % children[2 * i])
            append(r % children[2 * i + 1])
        rems = new[: len(children)]
    return [_gcd(n, r) for n, r in zip(numbers, rems)]


def _jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a & 1 == 0:
            a >>= 1
            if n & 7 in (3, 5):
                result = -result
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _strong_lucas(n):
    """Strong Lucas probable-prime test, Selfridge parameters (P = 1)."""
    d_param = 5
    while True:
        j = _jacobi(d_param, n)
        if j == -1:
            break
        if j == 0:
            return abs(d_param) == n
        d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
    q_param = (1 - d_param) // 4
    # n + 1 = d * 2**s with d odd (Jacobi(D, n) = -1 case).
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Binary ladder for (U_d, V_d, Q**d) modulo n, starting at k = 1.
    u = 1
    v = 1
    qk = q_param % n
    mask = 1 << (d.bit_length() - 2) if d > 1 else 0
    while mask:
        # Double k -> 2k.
        u = u * v % n
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if d & mask:
            # Increment k -> k + 1.  Representatives stay congruent
            # modulo n; the parity fix (+n, n odd) makes halving exact.
            old_u = u
            t = old_u + v
            u = t // 2 if t & 1 == 0 else (t + n) // 2
            t = d_param * old_u + v
            v = t // 2 if t & 1 == 0 else (t + n) // 2
            qk = qk * q_param % n
        mask >>= 1
    if u % n == 0 or v % n == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def _is_prime(n):
    """Baillie-PSW: strong Miller-Rabin base 2, then strong Lucas."""
    if n < 2:
        return False
    if n & 1 == 0:
        return n == 2
    if n < 9:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    r = _isqrt(n)
    if r * r == n:
        return False
    return _strong_lucas(n)


def _fermat_probe(n, steps=12):
    """A factor of n if its factors are close, else None.

    Checks a = ceil(sqrt(n)) .. a+steps-1 for a*a-n a perfect square.
    The sample semiprime 1000000007*1000000009 splits on step 0.
    """
    a = _isqrt(n)
    if a * a == n:
        return a
    a += 1
    b2 = a * a - n
    for _ in range(steps):
        b = _isqrt(b2)
        if b * b == b2 and b:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def _packed_brent(items, max_r=None, state=None):
    """Split composites in items once, packed four-to-a-walk.

    One Brent walk modulo M = product(items) advances every member's
    walk simultaneously (the residue modulo each member is that
    member's own walk).  Block products of (anchor - y) are checked
    with one gcd against M; a member whose gcd is nontrivial is
    extracted and removed, M shrinks to the survivors (residues
    unchanged), and the walk continues.  A member whose block product
    collapses to itself is replayed step by step; if that also
    collapses (both factors collided in one block), survivors restart
    on the next polynomial.

    With max_r set, the walk pauses after the phase with r = max_r
    and returns (splits, survivor_indices, state); passing state
    back resumes exactly where it paused, on the survivors only.
    """
    mods = list(items)
    active = list(range(len(mods)))
    out = {}
    if state is None:
        c, y, r = 1, 2, 1
    else:
        c, y, r = state
    while active:
        big_m = 1
        for idx in active:
            big_m *= mods[idx]
        y %= big_m
        restart = False
        while active and not restart:
            if max_r is not None and r > max_r:
                return out, active, (c, y, r)
            x = y
            # Advance y by r steps (the Brent anchor phase), unrolled.
            remaining = r
            while remaining >= 8:
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                y = (y * y + c) % big_m
                remaining -= 8
            while remaining:
                y = (y * y + c) % big_m
                remaining -= 1
            k = 0
            while k < r and active and not restart:
                ys = y
                block = r - k
                if block > 16:
                    block = 16
                q = 1
                remaining = block
                while remaining >= 4:
                    y = (y * y + c) % big_m
                    q *= x - y
                    y = (y * y + c) % big_m
                    q *= x - y
                    y = (y * y + c) % big_m
                    q *= x - y
                    y = (y * y + c) % big_m
                    q *= x - y
                    q %= big_m
                    remaining -= 4
                while remaining:
                    y = (y * y + c) % big_m
                    q = q * (x - y) % big_m
                    remaining -= 1
                if _gcd(q, big_m) > 1:
                    still = []
                    for idx in active:
                        n = mods[idx]
                        g = _gcd(q, n)
                        if g == 1:
                            still.append(idx)
                            continue
                        if g == n:
                            # Replay this member's block step by step.
                            xi = x % n
                            yi = ys % n
                            g = 1
                            while g == 1:
                                yi = (yi * yi + c) % n
                                g = _gcd(xi - yi, n)
                        if g == n or g == 1:
                            still.append(idx)
                            restart = True
                        else:
                            out[idx] = g
                    if len(still) < len(active):
                        active = still
                        if active:
                            # Shrink the packed modulus to survivors;
                            # residues modulo each survivor are kept.
                            big_m = 1
                            for idx in active:
                                big_m *= mods[idx]
                            y %= big_m
                            x %= big_m
                k += block
            r <<= 1
        # Degenerate polynomial for a survivor: next polynomial.
        c += 1
        y = 2
        r = 1
        if max_r is not None:
            return out, active, (c, y, r)
    return out, active, (c, y, r)


_PMINUS1_EXPONENTS = None


def _pminus1_exponents():
    """(E200, E2000 // E200), built lazily.

    E_B is lcm(1..B) times extra powers of the primes up to 50, so
    that v_p(E_B) covers any p-part of a 31-bit p-1 for small p
    (a B-smooth p-1 can still have v_2(p-1) far above log2(B)).
    """
    global _PMINUS1_EXPONENTS
    if _PMINUS1_EXPONENTS is None:
        def exponent(limit):
            result = 1
            for p in _small_primes(limit):
                q = p
                while q * p <= limit:
                    q *= p
                result *= q
                if p <= 50:
                    # Raise the p-part to cover p**e <= 2**31.
                    while q * p <= 2**31:
                        q *= p
                        result *= p
            return result

        e200 = exponent(200)
        _PMINUS1_EXPONENTS = (e200, exponent(2000) // e200)
    return _PMINUS1_EXPONENTS


def _packed_pminus1(items):
    """Pollard p-1 splits for a packed chunk: {index: factor}.

    One pow() modulo the product advances every member at once.
    Staged B=200 then B=2000 so a member whose both factors are
    200-smooth is caught at the first stage instead of collapsing
    to gcd == n at the second.  Members that collapse at a stage
    are retried singly with base 3 at that stage's bound.
    """
    big_m = 1
    for n in items:
        big_m *= n
    e200, ratio = _pminus1_exponents()
    out = {}
    packed_a = pow(2, e200, big_m)
    exponent = e200
    for stage in range(2):
        if stage:
            if len(out) == len(items):
                break
            packed_a = pow(packed_a, ratio, big_m)
            exponent *= ratio
        if _gcd(packed_a - 1, big_m) == 1:
            continue
        for idx, n in enumerate(items):
            if idx in out:
                continue
            g = _gcd(packed_a - 1, n)
            if g == n:
                g = _gcd(pow(3, exponent, n) - 1, n)
            if 1 < g < n:
                out[idx] = g
    return out


def _split_once(values):
    """One nontrivial factor of each hard composite in values.

    Packed Brent with a step budget first (most members split
    there); survivors get a packed Pollard p-1 stage (insurance for
    p-1-smooth prime factors, where rho would grind); any still
    unsplit resume their Brent walk exactly where it paused.
    """
    factors = [None] * len(values)
    groups = []  # (indices, brent_state) per original chunk
    survivors = []
    for i in range(0, len(values), 4):
        group = list(range(i, min(i + 4, len(values))))
        splits, left, state = _packed_brent(
            [values[idx] for idx in group], max_r=1024)
        for j, idx in enumerate(group):
            if j in splits:
                factors[idx] = splits[j]
        left_global = [group[j] for j in left]
        groups.append((left_global, state))
        survivors.extend(left_global)
    if survivors:
        # Packed p-1 on the survivors, regrouped into fours.
        still = set(survivors)
        for i in range(0, len(survivors), 4):
            group = survivors[i : i + 4]
            splits = _packed_pminus1([values[idx] for idx in group])
            for j, idx in enumerate(group):
                if j in splits:
                    factors[idx] = splits[j]
                    still.discard(idx)
        # Resume each chunk's Brent walk on its remaining members.
        for left_global, state in groups:
            remaining = [idx for idx in left_global if idx in still]
            if not remaining:
                continue
            splits, left, _ = _packed_brent(
                [values[idx] for idx in remaining], state=state)
            for j, idx in enumerate(remaining):
                factors[idx] = splits[j]
    return factors


def _distinct_small_primes(g):
    """Distinct prime factors of a batch-gcd result g.

    Every prime factor of g is below 30,000 and g is squarefree.
    Trial-divide by the primes below 1,000; a leftover below 1,000,000
    is prime, a larger leftover is split by the generic path.
    """
    factors = []
    for p in _PRIMES_1000:
        if p * p > g:
            break
        if g % p == 0:
            factors.append(p)
            while g % p == 0:
                g //= p
    if g > 1:
        if g < 1000000:
            factors.append(g)
        else:
            rest = []
            _factor_into(g, rest)
            factors.extend(sorted(set(rest)))
    return factors


def _classify(m, out, queue):
    """Dispose of m: prime/power/Fermat into out, else queue it.

    queue entries are (owner_index, value); out is the owner's list.
    Returns True if m was fully disposed of.
    """
    if m == 1:
        return True
    r = _isqrt(m)
    if r * r == m:
        queue.append(r)
        queue.append(r)
        return True
    approx = round(m ** (1.0 / 3.0))
    for cand in (approx - 1, approx, approx + 1):
        if cand > 1 and cand * cand * cand == m:
            queue.append(cand)
            queue.append(cand)
            queue.append(cand)
            return True
    f = _fermat_probe(m)
    if f is not None and 1 < f < m:
        queue.append(f)
        queue.append(m // f)
        return True
    if _is_prime(m):
        out.append(m)
        return True
    return False


def _factor_into(m, out):
    """Append all prime factors of m (unsorted) to out."""
    queue = [m]
    while queue:
        # Classify everything queued; collect hard composites.
        hard = []
        pending = queue
        queue = []
        for value in pending:
            if not _classify(value, out, queue):
                hard.append(value)
        if queue:
            queue.extend(hard)
            continue
        if not hard:
            break
        # Packed Brent in chunks of four, largest first so chunk
        # members have similar walk lengths.
        hard.sort(reverse=True)
        for value, f in zip(hard, _split_once(hard)):
            queue.append(f)
            queue.append(value // f)


def factor_all(numbers):
    """Prime factorisation (non-decreasing) of each number, as text."""
    unique = list(dict.fromkeys(numbers))
    # Out-of-spec guard (spec: X >= 2): never loop on 0 or negatives.
    sane = [n for n in unique if n >= 2]
    gcds = _batch_small_gcds(sane)
    gcd_of = dict(zip(sane, gcds))
    # Remaining cofactor per unique number after stripping small primes.
    remainders = []
    answers = {}
    for n in unique:
        g = gcd_of.get(n, 1)
        out = [n] if n < 2 else []
        m = n if n >= 2 else 1
        if g > 1:
            for p in _distinct_small_primes(g):
                while m % p == 0:
                    out.append(p)
                    m //= p
        answers[n] = out
        remainders.append(m)
    # Classify all remainders together so hard composites from the
    # whole batch pack into shared Brent walks, not one walk each.
    # Work items are (owner, value); hard chunks keep their owners.
    queue = [(n, m) for n, m in zip(unique, remainders) if m > 1]
    while queue:
        hard = []
        pending = queue
        queue = []
        for owner, value in pending:
            sub = []
            if _classify(value, answers[owner], sub):
                queue.extend((owner, v) for v in sub)
            else:
                hard.append((owner, value))
        if queue:
            queue.extend(hard)
            continue
        if not hard:
            break
        hard.sort(key=lambda item: item[1], reverse=True)
        values = [value for _, value in hard]
        for (owner, value), f in zip(hard, _split_once(values)):
            queue.append((owner, f))
            queue.append((owner, value // f))
    return [" ".join(map(str, sorted(answers[n]))) for n in numbers]


def main():
    if os.path.isdir("/input"):
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
        in_name = names[0]
        with open(os.path.join("/input", in_name), "rb") as fh:
            values = list(map(int, fh.read().split()))
        answers = factor_all(values[1 : 1 + values[0]])
        os.makedirs("/output", exist_ok=True)
        out_name = in_name[: -len(".in")] + ".out"
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write("\n".join(answers))
            fh.write("\n")
    else:
        # Local sample check only; the grader uses /input.
        values = list(map(int, sys.stdin.buffer.read().split()))
        if values:
            sys.stdout.write("\n".join(factor_all(values[1 : 1 + values[0]])))
            sys.stdout.write("\n")


if __name__ == "__main__":
    main()
