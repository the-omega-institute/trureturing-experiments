import D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicBlockTransport
import Mathlib.Data.ZMod.Basic

/-! A shared exact table for each of two Pell point-residue classes modulo 25. -/

set_option autoImplicit false
set_option warningAsError true

namespace PellJointAffine

open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicBlockTransport
open BlockCoordinates

abbrev Residue := ZMod 25
private abbrev State := BlockCoordinates Residue

private def scale (factor : Residue) (s : State) : State :=
  ⟨factor * s.u, factor * s.v, factor * s.z, factor * s.h, factor * s.k⟩

private theorem scale_mul (a b : Residue) (s : State) :
    scale a (scale b s) = scale (a * b) s := by
  cases s
  simp only [scale, mul_assoc]

private theorem step_scale (r factor : Residue) (s : State) (row : Fin 3) :
    step r (scale factor s) row = scale (factor ^ 2) (step r s row) := by
  rcases s with ⟨u, v, z, h, k⟩
  fin_cases row <;>
    norm_num [step, pinch, square, scale, Fin.ext_iff] <;>
    ring_nf <;> trivial

private theorem read_scale (factor : Residue) (s : State) :
    read (scale factor s) = factor * read s := by
  cases s
  simp only [BlockCoordinates.read, scale]
  ring

theorem unit_iff_mod5 (x : Residue) : IsUnit x ↔ x.val % 5 ≠ 0 := by
  have h : (List.finRange 25).all
      (fun i => decide (i.val.Coprime 25 ↔ i.val % 5 ≠ 0)) = true := by decide +kernel
  have hval : x.val.Coprime 25 ↔ x.val % 5 ≠ 0 :=
    of_decide_eq_true (List.all_eq_true.mp h ⟨x.val, x.val_lt⟩ (List.mem_finRange _))
  rw [← hval]
  simpa only [ZMod.natCast_zmod_val] using ZMod.isUnit_iff_coprime x.val 25

private theorem five_sq : (5 : Residue) * 5 = 0 := by decide +kernel

theorem affine_mul (a b c e d : Residue) :
    (a + 5*d*b) * (c + 5*d*e) = a*c + 5*d*(a*e + b*c) := by
  calc
    _ = a*c + 5*d*(a*e + b*c) + ((5 : Residue)*5)*d^2*b*e := by ring
    _ = _ := by rw [five_sq]; simp

theorem affine_inverse (a b c d : Residue) (h : a*b = 1) :
    (a + 5*d*c) * (b - 5*d*c*b^2) = 1 := by
  calc
    _ = a*b + 5*d*c*b*(1-a*b) - ((5 : Residue)*5)*d^2*c^2*b^2 := by ring
    _ = _ := by rw [h, five_sq]; simp

private def firstUnit (s : State) : Residue :=
  if s.u.val % 5 ≠ 0 then s.u else
  if s.v.val % 5 ≠ 0 then s.v else
  if s.z.val % 5 ≠ 0 then s.z else
  if s.h.val % 5 ≠ 0 then s.h else s.k

set_option maxRecDepth 8192 in
private def table2 : Vector Nat 285 := #v[
  0x00c04010000003661,
  0x0140803480023bcc1,
  0x01806044800713cc1,
  0x02410070000005201,
  0x030160a00000052a1,
  0x03c1c0d6c00e216a1,
  0x044200e6c004716a1,
  0x050261224018250c1,
  0x05c2c1524004c50c1,
  0x06832180000003d61,
  0x07036132400e25201,
  0x0782a1d2400475201,
  0x084401f0000003cc1,
  0x090462248010aa821,
  0x09844254800b5a961,
  0x0a4502790006aa8c1,
  0x0ac4a2a4801582821,
  0x0b44e2c90015328c1,
  0x0c05e2e90006abd61,
  0x0c85c3190001abcc1,
  0x0d468336c00b83ea1,
  0x0e06e36900150bcc1,
  0x0e86c399001533d61,
  0x0f4783b6c0105bea1,
  0x1007e3e2400923ea1,
  0x10c8441240044bea1,
  0x1188a440000001601,
  0x12062479000babe01,
  0x12866496c00183d61,
  0x1309637900155be01,
  0x1389a3c6c0100bd61,
  0x0c09e3f2401323d61,
  0x0e88250240049bd61,
  0x14ca45100000016a1,
  0x158aa546c01033cc1,
  0x160ae556c00b0bea1,
  0x164b05690001ad021,
  0x16ca85a6c00683cc1,
  0x170ac5b9000635201,
  0x17cbc5d2400633cc1,
  0x184c05e240155bc21,
  0x188c25f6c0015d2a1,
  0x18cb4576c0015bea1,
  0x190b663900150d021,
  0x198ba652400babc21,
  0x19cbe666c00b0d2a1,
  0x1a0261b2400132aa1,
  0x1a424132401532a01,
  0x0c4d2686c00681601,
  0x1ac366a2401032961,
  0x11cd06b6c00b816a1,
  0x1b4386c480015aa01,
  0x1b8281c480105a8c1,
  0x124dc6d2400b314c1,
  0x1bc3a15240060aaa1,
  0x1c4e01d2400682961,
  0x12ce26f6c010596a1,
  0x1c82a1624006aaa01,
  0x0dcde726c01031601,
  0x1cc3c174800b828c1,
  0x1d4e81e4800b0aa01,
  0x134ea7324006594c1,
  0x1e0ee769000ba9601,
  0x1e8ec7990010a96a1,
  0x0b8f6696c015814c1,
  0x1f8fa7c90015816a1,
  0x200f87f9001559601,
  0x0d8e4816c010a94c1,
  0x211068224018214c1,
  0x21d0c8524004c14c1,
  0x00d12880000002961,
  0x1ecd4122400b328c1,
  0x0bcd67b6c00181561,
  0x22cd88a480065aaa1,
  0x230da8b2401531601,
  0x2042c70240065a8c1,
  0x0e502716c01009561,
  0x2391a744800b32aa1,
  0x23d1c7524006a9601,
  0x244f29090006a9561,
  0x24d247d9001531561,
  0x1e128832400e21601,
  0x2010a952400471601,
  0x0112e9600000028c1,
  0x269329848015aa8c1,
  0x27136994800b0a821,
  0x275389a24015316a1,
  0x27d3c9b4801082aa1,
  0x2813e9c24001594c1,
  0x285409d6c0065bc21,
  0x289309e480015a821,
  0x28d34a224006a96a1,
  0x2913aa36c0010bd61,
  0x29d4ca590010aaa01,
  0x2a550a69001582a01,
  0x2a952a748010816a1,
  0x2b156a8900060a961,
  0x2b558a94800159421,
  0x2b95aaa2400b0bcc1,
  0x2bd449f2400b094c1,
  0x2c146af6c00b33c21,
  0x2c54aab9000132961,
  0x2c94eb14800b09421,
  0x2cd54b2240015bcc1,
  0x1a86448480105d0c1,
  0x06c6032480155d161,
  0x1008e2f90010abea1,
  0x0489040480015d201,
  0x2d0928c6c01583cc1,
  0x22894b490006ad161,
  0x1b06a4a90010ad2a1,
  0x1c098384800b850c1,
  0x10c724b9001583ea1,
  0x058864c4800b0d201,
  0x074703a4800bad161,
  0x1d09c3d90015852a1,
  0x2d51e4d6c010abcc1,
  0x2356a4e9001535161,
  0x2d87e4f2400b350c1,
  0x2dc7c3f2401035161,
  0x1e56eb66c00182961,
  0x2e49eb82401535201,
  0x2416cb96c015828c1,
  0x04c8030480065d2a1,
  0x2e8a041240065d0c1,
  0x2f1765024006ad201,
  0x24978ba6c010aa8c1,
  0x2f482422400685161,
  0x1f574bd6c0100a961,
  0x05474434800b352a1,
  0x3017ebe90006aa961,
  0x3097cc190001aa8c1,
  0x1d986b76c00b82aa1,
  0x3198ac4900150a8c1,
  0x32188c79001532961,
  0x1f17ac96c0105aaa1,
  0x32cdcca2400922aa1,
  0x3359873240044aaa1,
  0x33918346c00683e01,
  0x05168ce90001ad0c1,
  0x3291414480155a961,
  0x33c768f6c01033e01,
  0x05d9eb5900150d0c1,
  0x3302e8d4800baa961,
  0x30d703e24001352a1,
  0x1dd72c36c00682a01,
  0x32484bb240060d2a1,
  0x1fd92bc6c01032a01,
  0x34582d09000baaa01,
  0x34da4c5900155aa01,
  0x300da6e2401322961,
  0x320e675240049a961,
  0x355a80d6c00133e01,
  0x35820d46c0060be01,
  0x35dacd590015ad2a1,
  0x3601c106c0105bd61,
  0x365b0d69000685021,
  0x369b2d748001828c1,
  0x36c1a0e6c00b83d61,
  0x371b6d8900010d0c1,
  0x375b8d9480155aaa1,
  0x035bada2400609421,
  0x379aadb9001035021,
  0x37daede480100a8c1,
  0x039b4df2400b59601,
  0x385c00f2400133c21,
  0x38dc4e02400b5be01,
  0x391c6e16c0105d161,
  0x39422e2240060bc21,
  0x399cae36c00b85161,
  0x39dcce4900010a8c1,
  0x3a01e1124015abd61,
  0x3a5d0e56c00135201,
  0x3a9d2e69001032821,
  0x03dd4e74800ba96a1,
  0x3adbcdc4800baaaa1,
  0x041beeb2400131421,
  0x3b1c2e86c0060d201,
  0x3b5c8ec9000682821,
  0x045ceed48015596a1,
  0x0d116ca24001316a1,
  0x0ed988e24006096a1,
  0x2e0f491480065bea1,
  0x13cf07a480015be01,
  0x211207790001a94c1,
  0x0f92284480155bd61,
  0x2ed267e4800b33ea1,
  0x21cfe9290015094c1,
  0x1090e934800babd61,
  0x140fc804800b0be01,
  0x3b906942400133ea1,
  0x3bd04832401533e01,
  0x305deee6c00685201,
  0x3c528f02401033d61,
  0x341dcf16c00b852a1,
  0x0fd0878480105bcc1,
  0x3c92a85240060bea1,
  0x3d1e6952400683d61,
  0x349e8f26c0105d2a1,
  0x3d50a8624006abe01,
  0x315e4f56c01035201,
  0x10500874800b83cc1,
  0x0719c359000bad201,
  0x2f9ecef6c015850c1,
  0x0787acf900155d201,
  0x311eaf76c010ad0c1,
  0x0cd946e2401031561,
  0x0f0e6cc2400681561,
  0x3d9e0822400b33cc1,
  0x2fde2f66c00185161,
  0x3dd0cf3240065bcc1,
  0x31deef46c0100d161,
  0x3e05423480010aa01,
  0x3e5f0242400b31561,
  0x3e856f82400659561,
  0x3edf4f96c00b5bcc1,
  0x3f04c2b2401509601,
  0x3f5f8fa6c00183c21,
  0x089fafb900100d2a1,
  0x3f8482624001a9601,
  0x3fdfcfc6c00633ea1,
  0x08dfefd90015350c1,
  0x401f2fe6c0100bc21,
  0x095f70090001852a1,
  0x40a02289000182aa1,
  0x40e04294801581421,
  0x4105901900100aaa1,
  0x41609024800b59561,
  0x41a0b03240150be01,
  0x41c5b0448010a9421,
  0x4220f0524001abe01,
  0x09e11066c006352a1,
  0x424522d4800109601,
  0x42a13072400b33d61,
  0x0a215086c0100d021,
  0x0aa00ff90006ad0c1,
  0x42e0709240065bd61,
  0x0b20d0b6c00185021,
  0x3c184d148010594c1,
  0x25180c24801559561,
  0x32da0bf90010aaaa1,
  0x209a2cb4800159601,
  0x3cda6c64800b814c1,
  0x3358ed29001582aa1,
  0x2199ad34800b09601,
  0x2558cc84800ba9561,
  0x20d96c048006596a1,
  0x21590cd4800b316a1,
  0x430c6589001085161,
  0x43618594800b82a01,
  0x438c90c480105aa01,
  0x1521d0d24001096a1,
  0x43cb86448001aa961,
  0x1561f0e2400ba9421,
  0x440b25c480150a961,
  0x15e210f24006314c1,
  0x16a1b102401559421,
  0x444ca60240010bea1,
  0x44a22616c006850c1,
  0x44e2462900150a821,
  0x450cd116c010350c1,
  0x45629129000632a01,
  0x1762b1348001a9561,
  0x458cf1490001aa821,
  0x17a2d154801509561,
  0x45cc4679001082961,
  0x1822f164800b81601,
  0x19627174801059601,
  0x4615ea06c01083e01,
  0x26230a1900060d161,
  0x26561189000135161,
  0x26d48b090010ad201,
  0x27942a49001585201,
  0x46562ac48015a94c1,
  0x46a32ad24006abea1,
  0x29634ae6c00b35021,
  0x46d65192401533ea1,
  0x29a371a6c0010d161,
  0x2a1671b6c0065d021,
  0x2ad5cb36c01085201,
  0x351d6dd24015a9561,
  0x471d8e990015aaaa1,
  0x38238ea48010094c1,
  0x389db1c48001814c1,
  0x406170a6c00b5d0c1
]

set_option maxRecDepth 8192 in
private def table4 : Vector Nat 313 := #v[
  0x00c04010000003661,
  0x0180a040036b0a8af,
  0x0241007003700a8af,
  0x030160a0000005161,
  0x03c1c0d0001823d61,
  0x04822100000473ea1,
  0x01828130000b08000,
  0x0582a110000e23ea1,
  0x0602e0e00004c3d61,
  0x02434190001008000,
  0x074381b24004c2aa1,
  0x0803e1e2401822aa1,
  0x08c44210000003d61,
  0x0984a240000b31421,
  0x0a048270000109561,
  0x0ac54290000609561,
  0x0b85a2c0000181421,
  0x0c0582f00006316a1,
  0x0cc643100001816a1,
  0x0d86a3490004c02a1,
  0x0e4703790018980c1,
  0x0ec5e3a0001009421,
  0x0f4623c00010096a1,
  0x0fc4e3e0000659421,
  0x10452400000131561,
  0x110864290013c00c1,
  0x11c8c4590018202a1,
  0x120361c240100d201,
  0x1283849240060d0c1,
  0x1303a4b6c0150d2a1,
  0x1389a1e24001350c1,
  0x13c3c1f2400185201,
  0x144a0206c001ad2a1,
  0x150a65224004c52a1,
  0x15cac5524018252a1,
  0x168b2580000001561,
  0x16c20110000131601,
  0x174b8100000b81561,
  0x178ba5b000060a821,
  0x17c22150000609601,
  0x180b65f00015aa961,
  0x184241600001094c1,
  0x18cc4120000681421,
  0x190c661000105a961,
  0x1982e6500006814c1,
  0x19c1c1700001596a1,
  0x1a0ce66000155a821,
  0x1a4ca0d00010314c1,
  0x1a8cc69000010aaa1,
  0x1b4d86b0001081561,
  0x1b8306c00001a9421,
  0x1bcdc6d0000b0aaa1,
  0x1c068359001008201,
  0x1c46a4290006080c1,
  0x10c6c7248015082a1,
  0x1cc8c3790001a82a1,
  0x1d06e389000158161,
  0x114ea3948001300c1,
  0x1d81a0e0000b096a1,
  0x1dcd2760000baa821,
  0x1e0d60f0001509421,
  0x1e4da78000015aaa1,
  0x1e82a5c0001059561,
  0x1ecbe7a0000132821,
  0x1f42c7c0001031421,
  0x1f8c27d0000b82961,
  0x1fc84439000b08161,
  0x200863490015082a1,
  0x0d4888148006080c1,
  0x208704590001300c1,
  0x20c8a469000180201,
  0x0dd084748001a82a1,
  0x214904a480100be01,
  0x21c92862400b0d161,
  0x2209487480060bcc1,
  0x14896896c0100d201,
  0x2289852240150bea1,
  0x231164d240015d161,
  0x235184e4800133cc1,
  0x2389c4f4800183e01,
  0x1591e506c00185201,
  0x240ac5124001abea1,
  0x244a453240100be01,
  0x24ca692240060bcc1,
  0x254a8946c0150bea1,
  0x25d2c552400133cc1,
  0x260aa562400183e01,
  0x26932576c001abea1,
  0x275389b24004c3ea1,
  0x2813e9e2401823ea1,
  0x00d44a10000002961,
  0x28c5c30000150aa01,
  0x290742d0000b594c1,
  0x295482e000065a961,
  0x2994aa30001585021,
  0x29c603b00001aaa01,
  0x2a146a70000b5d161,
  0x2a4663d0000b5a8c1,
  0x2ad543200006a94c1,
  0x2b15633000100a821,
  0x2b558a90000b35161,
  0x2b87c250001081601,
  0x2bc7eae000015a8c1,
  0x2c0503f0001532aa1,
  0x2c560af0000b0d021,
  0x2c95c260000b0a8c1,
  0x2cd5eb200010852a1,
  0x2d5682a0001581601,
  0x2d880b400010a9601,
  0x2dd6cb5000010a961,
  0x2e082b60000b32821,
  0x2e570b700006ad2a1,
  0x2e8e0716c01008201,
  0x2ece27f6c006080c1,
  0x0d0e4444801008201,
  0x2f106736c001a82a1,
  0x2f4e6746c00158161,
  0x0e08e754800158161,
  0x2f84c2800006aaaa1,
  0x2fd64be000015d021,
  0x3016a2b000065a821,
  0x3056ec000015352a1,
  0x30876a40000b32961,
  0x30d4ec200010ad021,
  0x31078aa00015314c1,
  0x3147ac40000182821,
  0x31952c5000065d161,
  0x31cfe806c00b08161,
  0x32100706c015082a1,
  0x10902364800b08161,
  0x324e8826c001300c1,
  0x32904836c00180201,
  0x11872844800180201,
  0x32d0a889001009601,
  0x3310c1b240150d2a1,
  0x3350ecc4800b0bd61,
  0x33910cd90006094c1,
  0x14d12cf6c0060d0c1,
  0x341149148015096a1,
  0x3443e8b24001ad2a1,
  0x349a28c480015bd61,
  0x34da48d90001314c1,
  0x3511a8e9000181601,
  0x155aa8f6c001350c1,
  0x359309048001a96a1,
  0x35d22934801009601,
  0x361244c2400b0bd61,
  0x36526d848006094c1,
  0x26d28da6c0100be01,
  0x36d2a9b24015096a1,
  0x370a296240015bd61,
  0x375b89748001314c1,
  0x3792e984800181601,
  0x27dbe996c00183e01,
  0x3813e9a24001a96a1,
  0x385369c2401009601,
  0x38d38e224006094c1,
  0x3953ae46c015096a1,
  0x39dcc9e24001314c1,
  0x3a13c9f2400181601,
  0x3a9d2a06c001a96a1,
  0x3b5d8eb24004c16a1,
  0x3c1deee24018216a1,
  0x3c4d06a0000b85201,
  0x3c8ec6700006328c1,
  0x3cde468000150d161,
  0x035e6f100001abc21,
  0x3d0d477000105d201,
  0x039e2f40001083d61,
  0x3d4de7900006350c1,
  0x3d81e180000631601,
  0x3ddec6e00010328c1,
  0x3e1ee6f0000bad021,
  0x03df0f500001abd61,
  0x3e4f45d0000b5aa01,
  0x3e8f6f9000100d0c1,
  0x3ecc07b0000bad2a1,
  0x041f6fa0001033c21,
  0x3f1f25e00001850c1,
  0x045f4fc00015abea1,
  0x3f4f86200015a96a1,
  0x3f9fa63000060aa01,
  0x3fcfafd0000132a01,
  0x401fefe00015ad161,
  0x404fcff000060d021,
  0x04a0300000155bea1,
  0x1c974bb2401008201,
  0x11176c724006080c1,
  0x11d94bc24001a82a1,
  0x1d578bd2400158161,
  0x408bc60000155d2a1,
  0x055f9020000683c21,
  0x40dfc640000135021,
  0x05a01030000babea1,
  0x410eef200001ad161,
  0x05de904000150bc21,
  0x414f0f600006828c1,
  0x418f305000155d021,
  0x061eb06000150bd61,
  0x2058ec82400b08161,
  0x0d990ba24015082a1,
  0x0e57ac924001300c1,
  0x21192ca2400180201,
  0x06d96ce6c0100aa01,
  0x41d9848480150bea1,
  0x4219b079000b09561,
  0x0719d086c0060a8c1,
  0x2499e1d6c00b0d161,
  0x075a0d7900150aaa1,
  0x4249ed148001abea1,
  0x42a12d29000159561,
  0x07a14d36c001328c1,
  0x07da6d46c00182a01,
  0x25840d56c0015d161,
  0x081bcd690001aaaa1,
  0x12daed9900100aa01,
  0x42db08a4800b09561,
  0x225b30b900060a8c1,
  0x271b50c6c0060bcc1,
  0x435b6e1480150aaa1,
  0x43920dc4800159561,
  0x23e1cdd90001328c1,
  0x141bade9000182a01,
  0x27a1edf6c00133cc1,
  0x441d0e048001aaaa1,
  0x445c2e3480100aa01,
  0x449c4952400b09561,
  0x44dc712480060a8c1,
  0x3adc9146c01009601,
  0x455caeb240150aaa1,
  0x45934e62400159561,
  0x45e2ce748001328c1,
  0x461cee84800182a01,
  0x3be32e96c00181601,
  0x469deea24001aaaa1,
  0x46dd6ec240100aa01,
  0x475d91c240060a8c1,
  0x219dacb6c0150aaa1,
  0x47e3cee24001328c1,
  0x481dcef2400182a01,
  0x22da8f06c001aaaa1,
  0x09162b300010abe01,
  0x4857cb000015ad0c1,
  0x09642b10000133d61,
  0x09d66bf0001583e01,
  0x0a572c100015abcc1,
  0x48856410001082a01,
  0x48e44b80000b0d0c1,
  0x0aa46b9000015bc21,
  0x49184a5000010d201,
  0x0b187240001533cc1,
  0x0b550c3000100bea1,
  0x0be48a600006abcc1,
  0x49588ab0000632aa1,
  0x49a4aac00001ad201,
  0x49d8b25000150d201,
  0x0c64f260000b5bd61,
  0x0c98d270001583c21,
  0x0e94ca80000183ea1,
  0x0f24cad00010abc21,
  0x0f97f21000060bd61,
  0x4a18122000015d0c1,
  0x10183280000b0bc21,
  0x3b60e8590015096a1,
  0x12610ed6c00b0a961,
  0x3c11d0990001a96a1,
  0x135e10a6c0015a961,
  0x33e16d09000b0a961,
  0x38a18546c00b0bd61,
  0x1521b11900150d2a1,
  0x355ad0e900015a961,
  0x398af0f6c0015bd61,
  0x15e311090001ad2a1,
  0x2522313900100d201,
  0x4a624db4800b0a961,
  0x36a2729900060d0c1,
  0x3b2292a6c006094c1,
  0x4ae2b1b480150d2a1,
  0x4b1c116480015a961,
  0x37e591790001350c1,
  0x2662f189000185201,
  0x3ba5b196c001314c1,
  0x4ba411a48001ad2a1,
  0x4be371d480100d201,
  0x4c238e52400b0a961,
  0x4c63b30480060d0c1,
  0x4c9d51e240015a961,
  0x4ce651f48001350c1,
  0x4d23f204800185201,
  0x17204fb000010bcc1,
  0x4d4c87e0000b5d201,
  0x18a6b010000183cc1,
  0x19608f30000633e01,
  0x4da0af7000010d2a1,
  0x1ae6cf8000105be01,
  0x1b20d360000b83e01,
  0x1f20735000100bcc1,
  0x432530d9000b0d161,
  0x472549d6c00b09561,
  0x276572f900150bea1,
  0x43e212c900015d161,
  0x479412d6c00159561,
  0x282692e90001abea1,
  0x3925f31900100be01,
  0x4de61154800b0d161,
  0x4526337900060bcc1,
  0x4e23532480015d161,
  0x46671339000133cc1,
  0x3a667349000183e01,
  0x2a95ac6000010be01,
  0x2d251230001083ea1,
  0x4aa6f2b9000b0bd61,
  0x4b65d38900015bd61
]

/-- One packed row holds five base coordinates, five slopes, and three indices. -/
private def field (word offset width : Nat) : Nat :=
  (word >>> offset) % (2 ^ width)

private def point (base : Residue) (digit : Fin 5) : Residue :=
  base + 5 * (digit.val : Residue)

private def state {n : Nat} (table : Vector Nat n) (i : Fin n) (digit : Fin 5) : State :=
  let word := table[i]
  let coord (j : Nat) : Residue :=
    (field word (5*j) 5 : Residue) + 5 * (digit.val : Residue) *
      (field word (25 + 3*j) 3 : Residue)
  ⟨coord 0, coord 1, coord 2, coord 3, coord 4⟩

private def nextIndex {n : Nat} (table : Vector Nat n) (i : Fin n) (row : Fin 3) : Nat :=
  field table[i] (40 + 9*row.val) 9

private def successor {n : Nat} (table : Vector Nat n) (i : Fin n) (row : Fin 3) : Fin n :=
  if h : nextIndex table i row < n then ⟨nextIndex table i row, h⟩ else i

private def factor {n : Nat} (table : Vector Nat n) (base : Residue)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : Residue :=
  firstUnit (step (point base digit) (state table i digit) row)

private abbrev EdgeGood {n : Nat} (table : Vector Nat n) (base : Residue)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : Prop :=
  let f := factor table base i digit row
  nextIndex table i row < n ∧ f.val % 5 ≠ 0 ∧
    step (point base digit) (state table i digit) row = scale f (state table (successor table i row) digit)

private abbrev SideNonzero {n : Nat} (table : Vector Nat n) (base : Residue)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : Prop :=
  read (step (point base digit) (state table i digit) row) ≠ 0

private abbrev EntryGood {n : Nat} (table : Vector Nat n) (base : Residue)
    (exception : Fin 5) (i : Fin n) (digit : Fin 5) : Prop :=
  EdgeGood table base i digit 0 ∧ EdgeGood table base i digit 1 ∧ EdgeGood table base i digit 2 ∧
    (digit ≠ exception → SideNonzero table base i digit 0 ∧ SideNonzero table base i digit 1)

private def checkEntry {n : Nat} (table : Vector Nat n) (base : Residue)
    (exception : Fin 5) (i : Fin n) : Bool :=
  (List.finRange 5).all (fun digit => decide (EntryGood table base exception i digit))

private theorem entry_checked {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (i : Fin n) (digit : Fin 5) : EntryGood table base exception i digit :=
  of_decide_eq_true
    (List.all_eq_true.mp (List.all_eq_true.mp cert i (List.mem_finRange i)) digit (List.mem_finRange digit))

private theorem edge_checked {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : EdgeGood table base i digit row := by
  obtain ⟨h0, h1, h2, _⟩ := entry_checked cert i digit
  fin_cases row
  · exact h0
  · exact h1
  · exact h2

private theorem folded_state {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (digit : Fin 5) (rows : List (Fin 3)) (i : Fin n) (u : Residue)
    (hu : IsUnit u) :
    ∃ j v, IsUnit v ∧ rows.foldl (step (point base digit)) (scale u (state table i digit)) =
      scale v (state table j digit) := by
  induction rows generalizing i u with
  | nil => exact ⟨i, u, hu, rfl⟩
  | cons row rows ih =>
    obtain ⟨_, hf, heq⟩ := edge_checked cert i digit row
    simp only [List.foldl_cons, step_scale, heq, scale_mul]
    exact ih (successor table i row) (u ^ 2 * factor table base i digit row)
      ((hu.pow 2).mul ((unit_iff_mod5 _).mpr hf))

private theorem side_nonzero {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (digit : Fin 5) (hd : digit ≠ exception) (initial : Fin n)
    (hs : (seed : State) = scale 4 (state table initial digit))
    (rows : List (Fin 3)) (side : Fin 3) (hside : side = 0 ∨ side = 1) :
    read (step (point base digit) (rows.foldl (step (point base digit)) seed) side) ≠ 0 := by
  have h4 : IsUnit (4 : Residue) := (unit_iff_mod5 _).mpr (by decide +kernel)
  obtain ⟨i, u, hu, hi⟩ := folded_state cert digit rows initial 4 h4
  obtain ⟨h0, h1⟩ := (entry_checked cert i digit).2.2.2 hd
  have hn : SideNonzero table base i digit side := by
    rcases hside with rfl | rfl
    · exact h0
    · exact h1
  rw [hs, hi, step_scale, read_scale]
  intro hz
  obtain ⟨inverse, hinv⟩ := isUnit_iff_exists_inv'.mp (hu.pow 2)
  have h := congrArg (inverse * ·) hz
  rw [← mul_assoc, hinv, one_mul, mul_zero] at h
  exact hn h

set_option maxRecDepth 16384 in
set_option maxHeartbeats 20000000 in
private theorem table2_checked : (List.finRange 285).all (checkEntry table2 2 4) = true := by
  decide +kernel

set_option maxRecDepth 16384 in
set_option maxHeartbeats 20000000 in
private theorem table4_checked : (List.finRange 313).all (checkEntry table4 4 0) = true := by
  decide +kernel

/-- A nonzero comparison for any chronological prefix followed by a side row. -/
def SideCertificate (r : Residue) : Prop :=
  ∀ (rows : List (Fin 3)) (side : Fin 3), (side = 0 ∨ side = 1) →
    read (step r (rows.foldl (step r) seed) side) ≠ 0

theorem side_base_two (d : Fin 5) (hd : d ≠ 4) : SideCertificate (2 + 5*(d.val : Residue)) := by
  have hseed : ∀ d : Fin 5, (seed : State) = scale 4 (state table2 0 d) := by decide +kernel
  exact side_nonzero table2_checked d hd 0 (hseed d)

theorem side_base_four (d : Fin 5) (hd : d ≠ 0) : SideCertificate (4 + 5*(d.val : Residue)) := by
  have hseed : ∀ d : Fin 5, (seed : State) = scale 4 (state table4 0 d) := by decide +kernel
  exact side_nonzero table4_checked d hd 0 (hseed d)

theorem exceptions_word_31 :
    read (step (22 : Residue) (step 22 seed 2) 0) = 0 ∧
    read (step (4 : Residue) (step 4 seed 2) 0) = 0 := by decide +kernel

theorem side_for_successful_point (r : Residue)
    (hr : r = 2 ∨ r = 7 ∨ r = 12 ∨ r = 17 ∨ r = 9 ∨ r = 14 ∨ r = 19 ∨ r = 24) :
    SideCertificate r := by
  rcases hr with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact side_base_two 0 (by decide)
  · exact side_base_two 1 (by decide)
  · exact side_base_two 2 (by decide)
  · exact side_base_two 3 (by decide)
  · exact side_base_four 1 (by decide)
  · exact side_base_four 2 (by decide)
  · exact side_base_four 3 (by decide)
  · exact side_base_four 4 (by decide)

#print axioms PellJointAffine.unit_iff_mod5
#print axioms PellJointAffine.affine_inverse
#print axioms PellJointAffine.side_for_successful_point
#print axioms PellJointAffine.exceptions_word_31

end PellJointAffine
