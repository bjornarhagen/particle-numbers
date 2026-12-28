"""Rerun one experiment without overwriting the committed reference tables."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from experiments_util import ROOT, WITHHELD, experiment


def run(number):
    if number in WITHHELD:
        raise SystemExit(f"Study {number} is withheld in this edition. See ATTRIBUTION.md.")
    scripts = {1:["run.py"],
               2:["study.py","one_minimum.py","focus.py","tracking.py","probes.py"],
               3:["study.py","replay.py"],
               4:["core.py"],
               5:["paired.py","event.py"],
               6:["rotation.py"],
               7:["binding.py","release.py"],
               8:["disturb.py"],
               9:["turns.py"],
               10:["cloud.py"],
               11:["phase.py"],
               12:["sweep.py"],
               13:["response.py"],
               14:["isolate.py"],
               15:["escape.py"],
               16:["profiles.py"],
               17:["radial.py"],
               18:["compare.py"],
               19:["release3d.py"],
               20:["fold.py"],
               21:["barrier.py"],
               22:["impulse.py"],
               23:["cube.py"],
               24:["release.py"],
               25:["speeds.py"],
               26:["harmonics.py"],
               27:["revivals.py"],
               28:["shape.py"],
               29:["windows.py"],
               30:["tilt.py"],
               31:["clocks.py"],
               32:["after.py"],
               33:["zoom.py"],
               34:["open3d.py"],
               35:["dilation.py"],
               36:["flow.py"],
               37:["spectrum.py"],
               38:["ringing.py"],
               39:["radiation.py"],
               40:["emission.py"],
               41:["wavelength.py"],
               42:["decay.py"],
               43:["linear_clock.py"],
               44:["prepare.py"],
               45:["weak.py"],
               46:["pairing.py"],
               47:["escape.py"],
               48:["loss.py"],
               49:["duration.py"],
               50:["formation.py"],
               51:["spirals.py"],
               52:["isolation.py"],
               53:["zero.py"],
               54:["transport.py"],
               55:["collisions.py"],
               56:["interference.py"],
               57:["rotations.py"],
               58:["multiplication.py"],
               59:["recheck.py"],
               60:["passes.py"],
               61:["golden.py"],
               63:["partials.py"],
               65:["coupling.py"],
               66:["radix.py"],
               67:["drive.py"],
               68:["boundary.py"],
               69:["memory.py"],
               70:["cancel.py"],
               71:["tails.py"],
               72:["slips.py"],
               73:["deposits.py"],
               74:["levels.py"],
               75:["places.py"],
               76:["carries.py"],
               77:["returns.py"],
               78:["geometry.py"],
               79:["vectors.py"],
               80:["pairs.py"],
               81:["excursions.py"],
               82:["patterns.py"],
               83:["thresholds.py"],
               84:["shells.py"],
               85:["rays.py"],
               86:["cones.py"],
               87:["ladders.py"],
               88:["beats.py"],
               89:["homometry.py"],
               90:["transverse.py"],
               91:["recoil.py"],
               92:["saddle.py"],
               93:["shadows.py"],
               94:["echoes.py"],
               95:["audit.py"],
               96:["triples.py"],
               97:["bispectrum.py"],
               98:["mean.py"],
               99:["memory_ring.py"],
               100:["obstructions.py"],
               101:["contact.py"],
               102:["windows.py"],
               103:["neighborhoods.py"],
               104:["detectors.py"],
               105:["spectral.py"],
               106:["barriers.py"],
               107:["strides.py"],
               108:["fronts.py"],
               109:["waits.py"],
               110:["motifs.py"],
               111:["subsets.py"],
               112:["fractals.py"],
               113:["lifts.py"],
               114:["noise.py"],
               115:["protect.py"],
               116:["backstep.py"],
               117:["assemble.py"],
               118:["probes.py"],
               119:["launch.py"],
               120:["exact.py"],
               121:["decks.py"],
               122:["visibility.py"],
               123:["reach.py"],
               124:["triples.py"],
               125:["limits.py"],
               126:["gaps.py"],
               127:["sites.py"],
               128:["seven.py"],
               129:["recovery.py"],
               130:["constraints.py"],
               131:["rates.py"],
               132:["errors.py"],
               133:["mesh.py"],
               134:["six.py"],
               135:["margins.py"],
               136:["approach.py"],
               137:["optimum.py"],
               138:["refine.py"],
               139:["contact.py"],
               140:["blind.py"],
               141:["atoms.py"],
               142:["hidden.py"],
               143:["lines.py"],
               144:["mirror.py"],
               145:["labels.py"],
               146:["rebound.py"],
               147:["continuum.py"],
               148:["mixed.py"],
               149:["views.py"],
               150:["chains.py"],
               151:["axis.py"],
               152:["weights.py"],
               153:["pure.py"],
               154:["patterns.py"],
               155:["stencil.py"],
               156:["persist.py"],
               157:["necklaces.py"],
               158:["phase.py"],
               159:["minimum.py"],
               160:["binary.py"],
               161:["delay.py"],
               162:["history.py"],
               163:["low.py"],
               164:["spin.py"],
               165:["fold.py"],
               166:["secant.py"],
               167:["power.py"],
               168:["scale.py"],
               169:["probe.py"],
               170:["settle.py"],
               171:["split.py"],
               172:["precision.py"],
               173:["threshold.py"],
               174:["integer.py"],
               175:["modes.py"],
               176:["edge.py"],
               177:["ramps.py"],
               178:["nearest.py"],
               179:["gain.py"],
               180:["witness.py"],
               181:["basin.py"],
               182:["saddle.py"],
               183:["slips.py"],
               184:["longer.py"],
               185:["point.py"],
               186:["opposite.py"],
               187:["transfer.py"],
               188:["columns.py"],
               189:["perturb.py"],
               190:["pulse.py"],
               191:["midpoint.py"],
               192:["ripples.py"],
               193:["forecast.py"],
               194:["order.py"],
               195:["bands.py"],
               196:["cap.py"],
               197:["powers.py"],
               198:["regular.py"],
               199:["imaginary.py"],
               200:["distance.py"],
               201:["movies.py"],
               202:["flux.py"],
               203:["packet.py"],
               204:["current.py"],
               205:["obstacle.py"],
               206:["wave.py"],
               207:["ringdata.py"],
               208:["leak.py"],
               209:["curvature.py"],
               210:["protocol.py"],
               211:["smallpowers.py"],
               212:["equality.py"],
               213:["symmetry.py"],
               214:["peak.py"],
               216:["products.py"],
               217:["variational.py"],
               218:["evenpowers.py"],
               221:["adjoint.py"],
               222:["shortpowers.py"],
               224:["mixedroots.py"],
               225:["halforder.py"],
               226:["restricted.py"],
               227:["transition.py"],
               228:["halves.py"],
               229:["cutoff.py"],
               230:["resonance.py"],
               231:["kick.py"],
               232:["subsequences.py"],
               233:["minimum.py"],
               234:["reference.py"],
               235:["sound.py"],
               236:["ordinal.py"],
               237:["short.py"],
               238:["adaptive.py"],
               239:["unwrap.py"],
               240:["energy.py"],
               241:["branch.py"],
               242:["trace.py"],
               243:["offsets.py"],
               244:["cusp.py"],
               245:["five.py"],
               246:["critical.py"],
               247:["phaseviews.py"],
               248:["global_turn.py"],
               249:["calibrated.py"],
               250:["rayrates.py"],
               251:["gramrate.py"],
               252:["interference.py"],
               253:["span.py"],
               254:["octupole.py"],
               255:["seven.py"],
               256:["circles.py"],
               257:["jets.py"],
               258:["amplitude.py"],
               259:["single.py"],
               260:["loops.py"],
               261:["outcomes.py"],
               262:["threshold.py"],
               263:["fivecost.py"],
               264:["offaxis.py"],
               265:["coplanar.py"],
               266:["correlation.py"],
               267:["cyclic.py"],
               268:["precision.py"],
               269:["asymmetric.py"],
               270:["dipole.py"],
               271:["decisions.py"],
               272:["adaptive.py"],
               273:["twoaxes.py"],
               274:["shifts.py"],
               275:["movie.py"],
               276:["lag.py"],
               277:["angles.py"],
               278:["oblique.py"],
               279:["perpendicular.py"],
               280:["snapshots.py"],
               281:["centre.py"],
               282:["twoframes.py"],
               283:["risk.py"],
               284:["minors.py"],
               285:["cascade.py"],
               286:["horizon.py"],
               287:["passage.py"],
               288:["coherence.py"],
               289:["shutter.py"],
               290:["clocks.py"],
               291:["eyes.py"],
               292:["chords.py"],
               293:["forecast.py"],
               294:["opposite.py"],
               295:["match.py"],
               296:["look.py"],
               297:["square.py"],
               298:["carrier.py"],
               299:["transient.py"],
               300:["aperture.py"],
               301:["projections.py"],
               302:["scales.py"],
               303:["edge.py"],
               304:["spectrum.py"],
               305:["movies.py"],
               306:["pair.py"],
               307:["forcing.py"],
               308:["flat.py"],
               309:["clock.py"],
               310:["settled.py"],
               311:["sorter.py"],
               312:["regions.py"],
               313:["correction.py"],
               314:["add.py"],
               315:["tipping.py"],
               316:["boundary.py"],
               317:["single.py"],
               318:["screen.py"],
               319:["switches.py"],
               320:["moving.py"],
               321:["noise.py"],
               322:["drift.py"],
               323:["transition.py"],
               324:["bins.py"],
               325:["asymmetry.py"],
               326:["uniform.py"],
               327:["retune.py"],
               328:["packing.py"],
               329:["radius.py"],
               330:["energy.py"],
               331:["waits.py"],
               332:["order.py"],
               333:["coins.py"],
               334:["rate.py"],
               335:["precision.py"],
               336:["current.py"],
               337:["second.py"],
               338:["product.py"],
               339:["neartick.py"],
               340:["aim.py"],
               341:["budget.py"],
               342:["layers.py"],
               343:["loops.py"],
               344:["carriers.py"],
               345:["unitclock.py"],
               346:["shifts.py"],
               347:["wiring.py"],
               348:["golden.py"],
               349:["diamonds.py"],
               350:["signs.py"],
               351:["pulses.py"],
               352:["powers.py"],
               353:["root.py"],
               354:["quadrature.py"],
               355:["dip.py"],
               356:["blocks.py"],
               357:["bright.py"],
               358:["pairs.py"],
               359:["kicks.py"],
               360:["marks.py"],
               361:["disks.py"],
               362:["arcs.py"],
               363:["oneangle.py"],
               364:["photons.py"],
               365:["looks.py"],
               366:["escape.py"],
               367:["extent.py"],
               368:["transfer.py"],
               369:["mode.py"],
               370:["records.py"],
               371:["frames.py"],
               372:["tangent.py"],
               373:["span.py"],
               374:["frontier.py"],
               375:["sharp.py"],
               376:["periods.py"],
               377:["clockfit.py"],
               378:["screenwaves.py"],
               379:["fastest.py"],
               380:["grids.py"],
               381:["twomovies.py"],
               382:["transition.py"],
               383:["blur.py"],
               384:["rotate.py"],
               385:["counts.py"],
               386:["crossing.py"],
               387:["arrows.py"],
               388:["cameras.py"],
               389:["switches.py"],
               390:["projections.py"],
               391:["jitter.py"],
               392:["crossover.py"],
               393:["gaps.py"],
               394:["shared.py"],
               395:["oneleft.py"],
               396:["capacity.py"],
               397:["splits.py"],
               398:["sorter.py"],
               399:["singlezero.py"],
               400:["ports.py"],
               401:["unique.py"],
               402:["branch.py"],
               403:["walks.py"],
               404:["four.py"],
               405:["slip.py"],
               406:["shells.py"],
               407:["blind.py"],
               408:["peaks.py"],
               409:["steady.py"],
               410:["boundaries.py"],
               411:["filter.py"],
               412:["exponent.py"],
               413:["shellgame.py"],
               414:["delays.py"],
               415:["lifts.py"],
               416:["timing.py"],
               417:["inbound.py"],
               418:["polynomial.py"],
               419:["oneturn.py"],
               420:["exits.py"],
               421:["power.py"],
               422:["counting.py"],
               423:["diameters.py"],
               424:["threshold.py"],
               425:["doubling.py"],
               426:["residues.py"],
               427:["drift.py"],
               428:["neighbors.py"],
               429:["weights.py"],
               430:["bracket.py"],
               431:["oddcycles.py"],
               432:["harmonics.py"],
               433:["amplitudes.py"],
               434:["finite.py"],
               435:["staircase.py"],
               436:["noisy.py"],
               437:["distance.py"],
               438:["bandwidth.py"],
               439:["together.py"],
               440:["midpoint.py"],
               441:["seam.py"],
               442:["halfstep.py"],
               443:["equal.py"],
               444:["sines.py"],
               445:["sparse.py"],
               446:["maximum.py"],
               447:["sites.py"],
               448:["fourpoints.py"],
               449:["latezero.py"],
               450:["evolution.py"],
               451:["fibclock.py"],
               452:["native.py"],
               453:["twoorders.py"],
               454:["pelltime.py"],
               455:["onlytime.py"],
               456:["ripple.py"],
               457:["nodes.py"],
               458:["compass.py"],
               459:["spectrum.py"],
               460:["opposites.py"],
               461:["sixsites.py"],
               462:["sparse.py"],
               463:["masking.py"],
               464:["heights.py"],
               465:["twins.py"],
               466:["bands.py"],
               467:["third.py"],
               468:["grid.py"],
               469:["movie.py"],
               470:["turns.py"],
               471:["early.py"],
               472:["ceiling.py"],
               473:["trigger.py"],
               474:["aliases.py"],
               475:["zero.py"],
               476:["triangle.py"],
               477:["strobe.py"],
               478:["peaks.py"],
               479:["exposure.py"],
               480:["shutter.py"],
               481:["ratio.py"],
               482:["height.py"],
               483:["drift.py"],
               484:["pace.py"],
               485:["lap.py"],
               486:["gain.py"],
               487:["small.py"],
               488:["marker.py"],
               489:["order.py"],
               490:["ripples.py"],
               491:["tolerance.py"],
               492:["break.py"],
               493:["witness.py"],
               494:["gates.py"],
               495:["opposite.py"],
               496:["subtract.py"],
               497:["repair.py"],
               498:["sidebands.py"],
               499:["array.py"],
               500:["placement.py"],
               501:["slow.py"],
               502:["pairs.py"],
               503:["aperture.py"],
               504:["frames.py"],
               505:["overlap.py"],
               506:["separation.py"],
               507:["spacing.py"],
               508:["reflect.py"],
               509:["singletons.py"],
               510:["quarter.py"],
               511:["margin.py"],
               512:["window.py"],
               513:["mimic.py"],
               514:["tolerance.py"],
               515:["stride.py"],
               516:["block.py"],
               517:["detune.py"],
               518:["band.py"],
               519:["split.py"],
               520:["slip.py"],
               521:["alias.py"],
               522:["many.py"],
               523:["ceiling.py"],
               524:["label.py"],
               525:["golden.py"],
               526:["boundary.py"],
               527:["anchor.py"],
               528:["gain.py"],
               529:["false.py"],
               530:["affine.py"],
               531:["pilot.py"],
               532:["trigger.py"],
               533:["swings.py"],
               534:["timing.py"],
               535:["limits.py"],
               536:["visibility.py"],
               537:["choice.py"],
               538:["horizon.py"],
               539:["adjacent.py"],
               540:["tail.py"],
               541:["response.py"],
               542:["rounding.py"],
               543:["causal.py"],
               544:["eraser.py"],
               545:["detector.py"],
               546:["density.py"],
               547:["settings.py"],
               548:["pilot.py"],
               549:["mixing.py"],
               550:["latch.py"],
               551:["packets.py"],
               552:["bonds.py"],
               553:["coherent.py"],
               554:["precision.py"],
               555:["transport.py"],
               556:["parity.py"],
               557:["ports.py"],
               558:["frames.py"],
               559:["inverse.py"],
               560:["reference.py"],
               561:["records.py"],
               562:["early.py"],
               563:["access.py"],
               564:["curvature.py"],
               565:["release.py"],
               566:["invariants.py"],
               567:["relay.py"],
               568:["shared.py"],
               569:["certificate.py"],
               570:["corridor.py"],
               571:["joint.py"],
               572:["parity.py"],
               573:["centroid.py"],
               574:["coincidence.py"],
               575:["enclosure.py"],
               576:["receiver.py"],
               577:["threshold.py"],
               578:["exclusion.py"],
               579:["moment.py"],
               580:["origins.py"],
               581:["output.py"],
               582:["quartic.py"],
               583:["offset.py"],
               584:["delay.py"],
               585:["reversal.py"],
               586:["changes.py"],
               587:["cascade.py"],
               588:["identity.py"],
               589:["slope.py"],
               590:["echo.py"],
               591:["phases.py"],
               592:["references.py"],
               593:["stages.py"],
               594:["clockwork.py"],
               595:["kernel.py"],
               596:["rhythm.py"],
               597:["horizon.py"],
               598:["trapped.py"],
               599:["fronts.py"],
               600:["beats.py"],
               601:["scatter.py"],
               602:["mirror.py"],
               603:["trigger.py"],
               604:["resolution.py"],
               605:["counter.py"],
               606:["compass.py"],
               607:["pattern.py"],
               608:["majority.py"],
               609:["product.py"],
               610:["resonance.py"],
               611:["star.py"],
               612:["edge.py"],
               613:["escape.py"],
               614:["relay.py"],
               615:["tuning.py"],
               616:["margin.py"],
               617:["distance.py"],
               618:["turn.py"],
               619:["movie.py"],
               620:["latch.py"],
               621:["offset.py"],
               622:["calibration.py"],
               623:["observer.py"],
               624:["aperture.py"],
               625:["ratios.py"],
               626:["distortion.py"],
               627:["limits.py"],
               628:["transfer.py"],
               629:["exposures.py"],
               630:["return.py"],
               631:["balance.py"],
               632:["contrast.py"],
               633:["detuning.py"],
               634:["ringing.py"],
               635:["delay.py"],
               636:["reference.py"],
               637:["audit.py"],
               638:["oscillator.py"],
               639:["copy.py"],
               640:["margins.py"],
               641:["echoes.py"],
               642:["separation.py"],
               643:["attenuation.py"],
               644:["examples.py"],
               645:["persistence.py"],
               646:["phase.py"],
               647:["decoder.py"],
               648:["loss.py"],
               649:["universal.py"],
               650:["evidence.py"],
               651:["history.py"],
               652:["rotation.py"],
               653:["switching.py"],
               654:["pointer.py"],
               655:["window.py"],
               656:["unlabeled.py"],
               657:["feedback.py"],
               658:["ceiling.py"],
               659:["enclosure.py"],
               660:["counter.py"],
               661:["delayed.py"],
               662:["cutoff.py"],
               663:["coin.py"],
               664:["volatility.py"],
               665:["fluctuations.py"],
               666:["flux.py"],
               667:["switchboard.py"],
               668:["attenuator.py"],
               669:["tuning.py"],
               670:["bursts.py"],
               671:["timescales.py"],
               672:["replication.py"],
               673:["basin.py"],
               674:["closure.py"],
               675:["masks.py"],
               676:["sectors.py"],
               677:["reach.py"]}
    build = ROOT / "build"
    build.mkdir(exist_ok=True)
    src = experiment(number)
    folder = Path(tempfile.mkdtemp(prefix=src.name+"-", dir=build))
    for file in src.iterdir():
        if file.suffix in {".py",".c",".cpp",".hpp",".html"} or file.name == "lengths.csv":
            shutil.copyfile(file, folder/file.name)
    if number == 5:
        for name in ("field.py", "study.py", "box.cpp", "tracking.py"):
            shutil.copyfile(experiment(2)/name, folder/name)
    formation = number in (50, 52, 53, 54)
    cartesian = number <= 15 or number in (18, 19) or formation
    if cartesian and number >= 6:
        shutil.copyfile(experiment(4)/"core.py", folder/"core.py")
    if cartesian and number >= 7:
        for n, name in ((5, "coupled.cpp"), (6, "rotation.py")):
            shutil.copyfile(experiment(n)/name, folder/name)
    if cartesian and number >= 8:
        for name in ("binding.py", "release.py"):
            shutil.copyfile(experiment(7)/name, folder/name)
    if cartesian and number >= 9:
        for name in ("tracker.py", "disturb.py"):
            shutil.copyfile(experiment(8)/name, folder/name)
    if cartesian and number >= 11:
        for name in ("cloud.py", "winding.py"):
            shutil.copyfile(experiment(10)/name, folder/name)
    if number == 12:
        shutil.copyfile(experiment(11)/"phase.py", folder/"phase.py")
    if number in (14, 15, 18, 19) or formation:
        shutil.copyfile(experiment(13)/"track.py", folder/"track.py")
    if number in (15, 18, 19) or formation:
        for name in ("isolate.py", "linear.cpp", "linear.py"):
            shutil.copyfile(experiment(14)/name, folder/name)
    # Follow the dependencies back from the radiation studies. The cube
    # calculations also use steady profiles but need no radial time stepper.
    needs_decay = number in (44, 45, 48)
    needs_emission = number in (41, 42) or needs_decay
    needs_spectrum = number in (38, 39, 40, 46, 61, 67, 69, 70, 80, 85) or needs_emission
    needs_fold = number in (21, 22, 32, 37) or needs_spectrum
    needs_radial = number in (20, 74) or needs_fold
    needs_cube = number in (24, 28, 31, 34, 43)
    if number in (17, 18, 19, 23, 35, 57, 65, 71, 88, 91) or needs_cube or needs_radial:
        shutil.copyfile(experiment(16)/"profiles.py", folder/"profiles.py")
    if number in (18, 19) or formation:
        for name in ("escape.py", "sponge.cpp"):
            shutil.copyfile(experiment(15)/name, folder/name)
    if needs_radial:
        for name in ("radial.py", "radial.cpp", "modes.py"):
            shutil.copyfile(experiment(17)/name, folder/name)
    if needs_fold:
        shutil.copyfile(experiment(20)/"fold.py", folder/"fold.py")
    if number in (22, 32):
        shutil.copyfile(experiment(21)/"barrier.py", folder/"barrier.py")
    if needs_cube:
        shutil.copyfile(experiment(23)/"cube.py", folder/"cube.py")
    if number in (28, 31, 34):
        for name in ("release.py", "evolve.cpp"):
            shutil.copyfile(experiment(24)/name, folder/name)
    if number == 33:
        for name in ("windows.py", "walls.cpp"):
            shutil.copyfile(experiment(29)/name, folder/name)
    if number == 34:
        shutil.copyfile(experiment(28)/"shape.py", folder/"shape.py")
    if needs_spectrum:
        shutil.copyfile(experiment(37)/"spectrum.py", folder/"spectrum.py")
    if needs_emission:
        shutil.copyfile(experiment(40)/"emission.py", folder/"emission.py")
    if needs_decay:
        shutil.copyfile(experiment(42)/"decay.py", folder/"decay.py")
    if number == 45:
        shutil.copyfile(experiment(41)/"wavelength.py", folder/"wavelength.py")
    if number in (45, 48):
        shutil.copyfile(experiment(44)/"prepare.py", folder/"prepare.py")
    if number in (47, 49):
        shutil.copyfile(experiment(33)/"bands.csv", folder/"bands.csv")
    if number in (49, 73):
        for name in ("escape.py", "independent.cpp"):
            shutil.copyfile(experiment(47)/name, folder/name)
    if number == 73:
        shutil.copyfile(experiment(47)/"results.csv", folder/"results.csv")
    if number in (52, 53, 54):
        for name in ("formation.py", "detector.py", "turns.csv"):
            shutil.copyfile(experiment(50)/name, folder/name)
    if number in (53, 54):
        shutil.copyfile(experiment(52)/"isolation.py", folder/"isolation.py")
    if number in (60, 68, 78):
        for name in ("recheck.py", "confirm.cpp"):
            shutil.copyfile(experiment(59)/name, folder/name)
    if number == 60:
        shutil.copyfile(experiment(59)/"check.py", folder/"verify_cells.py")
    if number == 63:
        shutil.copyfile(experiment(37)/"modes.csv", folder/"modes.csv")
        shutil.copyfile(experiment(38)/"trials.csv", folder/"trials.csv")
    if number in (65, 71, 88, 91):
        shutil.copyfile(experiment(57)/"axial.cpp", folder/"axial.cpp")
    if number in (66, 75, 76, 77, 82):
        for name in ("peaks.csv", "trials.csv"):
            shutil.copyfile(experiment(61)/name, folder/name)
    if number in (69, 70, 80):
        shutil.copyfile(experiment(67)/"drive.py", folder/"drive.py")
    if number in (71, 88, 91):
        for name in ("coupling.py", "flux.cpp"):
            shutil.copyfile(experiment(65)/name, folder/name)
    if number == 71:
        for table in ("history", "starts"):
            shutil.copyfile(experiment(65)/(table+".csv"), folder/(table+"65.csv"))
    if number == 78:
        shutil.copyfile(experiment(59)/"zeros.csv", folder/"zeros.csv")
    if number == 79:
        for name in ("words.csv", "history.csv"):
            shutil.copyfile(experiment(69)/name, folder/name)
    if number == 80:
        shutil.copyfile(experiment(69)/"readout.csv", folder/"readout.csv")
    if number in (81, 83, 86, 89, 92, 95, 96, 103, 110, 111, 115, 117, 120, 130):
        for name in ("slips.py", "ring.cpp"):
            shutil.copyfile(experiment(72)/name, folder/name)
    if number in (83, 106, 115):
        shutil.copyfile(experiment(72)/"trials.csv", folder/"trials72.csv")
    if number == 85:
        shutil.copyfile(experiment(61)/"golden.py", folder/"golden.py")
        for name in ("trials", "peaks"):
            shutil.copyfile(experiment(61)/(name+".csv"), folder/(name+"61.csv"))
    if number in (86, 92):
        shutil.copyfile(experiment(83)/"thresholds.py", folder/"thresholds.py")
    if number == 86:
        shutil.copyfile(experiment(83)/"trials.csv", folder/"trials83.csv")
    if number == 87:
        shutil.copyfile(experiment(84)/"shells.py", folder/"shells.py")
    if number in (88, 91):
        shutil.copyfile(experiment(71)/"tails.py", folder/"tails.py")
    if number == 92:
        shutil.copyfile(experiment(86)/"cones.py", folder/"cones.py")
        shutil.copyfile(experiment(86)/"trials.csv", folder/"trials86.csv")
    if number in (92, 96, 103, 110, 111, 115, 117, 120, 130):
        for name in ("chords.py", "chord.hpp"):
            shutil.copyfile(experiment(95)/name, folder/name)
    if number in (95, 96, 103, 110, 111, 130):
        shutil.copyfile(experiment(89)/"homometry.py", folder/"homometry.py")
    if number == 95:
        for table in ("trials", "changes", "snapshot", "forecasts"):
            shutil.copyfile(experiment(89)/(table+".csv"), folder/(table+"89.csv"))
    if number == 99:
        for name in ("resolution.csv", "windows.csv"):
            shutil.copyfile(experiment(97)/name, folder/name)
    if number == 105:
        shutil.copyfile(experiment(84)/"lattice.csv", folder/"lattice.csv")
    if number in (106, 115):
        shutil.copyfile(experiment(72)/"final.csv", folder/"final72.csv")
        shutil.copyfile(experiment(103)/"trials.csv", folder/"trials103.csv")
    if number == 109:
        shutil.copyfile(experiment(107)/"controls.csv", folder/"controls107.csv")
    if number == 111:
        shutil.copyfile(experiment(103)/"pairs.csv", folder/"pairs103.csv")
    waves = (128, 133, 136, 139, 142, 146, 148, 150, 154, 155, 184, 191)
    if number in (115, 117, 119, 120, 121, 124, *waves):
        shutil.copyfile(experiment(106)/"barriers.py", folder/"barriers.py")
    if number in (117, 119, 120, 121, 124, *waves):
        shutil.copyfile(experiment(115)/"protect.py", folder/"protect.py")
    if number == 118:
        shutil.copyfile(experiment(103)/"library.csv", folder/"library.csv")
    if number in (119, 121, 124, *waves):
        shutil.copyfile(experiment(72)/"slips.py", folder/"slips.py")
        shutil.copyfile(experiment(95)/"chords.py", folder/"chords.py")
    if number in (119, 120, 121, 124, *waves):
        shutil.copyfile(experiment(115)/"check.py", folder/"check115.py")
    if number in (120, 121, 124, *waves):
        shutil.copyfile(experiment(119)/"launch.py", folder/"launch.py")
        shutil.copyfile(experiment(119)/"check.py", folder/"check119.py")
    if number == 120:
        for table in ("blocks", "trials"):
            shutil.copyfile(experiment(117)/(table+".csv"), folder/(table+"117.csv"))
    if number == 122:
        for name in ("masks.csv", "trials.csv", "changes.csv"):
            shutil.copyfile(experiment(111)/name, folder/name)
    if number == 123:
        for source in (119, 121):
            for table in ("trials", "envelope", "patches"):
                shutil.copyfile(experiment(source)/(table+".csv"), folder/(table+str(source)+".csv"))
    if number == 124:
        for table in ("masks", "trials"):
            shutil.copyfile(experiment(111)/(table+".csv"), folder/(table+"111.csv"))
    if number == 125:
        for source in (115, 119, 120, 121):
            shutil.copyfile(experiment(source)/"trials.csv", folder/f"trials{source}.csv")
        shutil.copyfile(experiment(115)/"checkpoints.csv", folder/"checkpoints115.csv")
        shutil.copyfile(experiment(120)/"classes.csv", folder/"classes120.csv")
    if number == 127:
        for source in (119, 121, 124):
            shutil.copyfile(experiment(source)/"patches.csv", folder/f"patches{source}.csv")
    if number in waves:
        shutil.copyfile(experiment(125)/"limits.py", folder/"limits.py")
        shutil.copyfile(experiment(125)/"check.py", folder/"check125.py")
    if number in (128, 133, 136):
        shutil.copyfile(experiment(127)/"sites.py", folder/"sites.py")
    if number == 128:
        shutil.copyfile(experiment(127)/"events.csv", folder/"events127.csv")
    if number == 130:
        shutil.copyfile(experiment(111)/"subsets.py", folder/"subsets.py")
        shutil.copyfile(experiment(111)/"masks.csv", folder/"masks111.csv")
    if number in (136, 139, 146, 148, 150, 154, 184):
        for table in ("trials", "patches"):
            shutil.copyfile(experiment(124)/(table+".csv"), folder/(table+"124.csv"))
    if number == 137:
        shutil.copyfile(experiment(135)/"margins.py", folder/"margins.py")
    if number == 138:
        shutil.copyfile(experiment(133)/"contacts.csv", folder/"contacts133.csv")
    if number in (139, 148, 184):
        for table in ("trials", "patches"):
            shutil.copyfile(experiment(136)/(table+".csv"), folder/(table+"136.csv"))
    if number == 142:
        for n, name in ((96, "masks"), (103, "pairs"), (140, "pairs")):
            shutil.copyfile(experiment(n)/(name+".csv"), folder/f"{name}{n}.csv")
    if number in (146, 148, 150, 154, 184):
        for table in ("trials", "patches"):
            shutil.copyfile(experiment(139)/(table+".csv"), folder/(table+"139.csv"))
    if number in (148, 150, 154, 155, 184, 191):
        shutil.copyfile(experiment(146)/"rebound.py", folder/"rebound.py")
        shutil.copyfile(experiment(146)/"check.py", folder/"check146.py")
    if number in (150, 154, 184):
        shutil.copyfile(experiment(139)/"states.csv", folder/"states139.csv")
    if number in (154, 184):
        shutil.copyfile(experiment(150)/"chains.py", folder/"chains.py")
        for table in ("trials", "patches", "states"):
            shutil.copyfile(experiment(148)/(table+".csv"), folder/(table+"148.csv"))
    if number in (155, 165):
        for table in ("trials", "patches"):
            shutil.copyfile(experiment(142)/(table+".csv"), folder/(table+"142.csv"))
    if number in (166, 168):
        for name in ("steps.csv", "targets.csv"):
            shutil.copyfile(experiment(156)/name, folder/name)
    if number == 167:
        shutil.copyfile(experiment(156)/"attempts.csv", folder/"attempts156.csv")
    if number == 168:
        shutil.copyfile(experiment(156)/"persist.py", folder/"persist.py")
        shutil.copyfile(experiment(156)/"check.py", folder/"replay156.py")
        for name in ("steps", "attempts"):
            shutil.copyfile(experiment(153)/(name+".csv"), folder/(name+"153.csv"))
    if number == 169:
        shutil.copyfile(experiment(139)/"sectors.csv", folder/"sectors139.csv")
        for n in (139, 148):
            shutil.copyfile(experiment(n)/"trials.csv", folder/f"trials{n}.csv")
    if number in (171, 175, 177):
        shutil.copyfile(experiment(160)/"masks.csv", folder/"masks.csv")
        shutil.copyfile(experiment(160)/"trials.csv", folder/"trials160.csv")
    if number in (176, 182, 185):
        shutil.copyfile(experiment(165)/"sweep.csv", folder/"sweep165.csv")
    if number == 181:
        for n in (142, 155):
            shutil.copyfile(experiment(n)/"trials.csv", folder/f"trials{n}.csv")
    if number in (183, 189, 192, 196, 199):
        for name in ("steps.csv", "attempts.csv"):
            shutil.copyfile(experiment(156)/name, folder/name)
    if number == 184:
        shutil.copyfile(experiment(136)/"states.csv", folder/"states136.csv")
        shutil.copyfile(experiment(139)/"sectors.csv", folder/"sectors139.csv")
        shutil.copyfile(experiment(154)/"patterns.py", folder/"patterns.py")
        shutil.copyfile(experiment(154)/"check.py", folder/"check154.py")
        for name in ("trials", "patches", "states", "sectors"):
            shutil.copyfile(experiment(154)/(name+".csv"), folder/(name+"154.csv"))
    if number in (185, 191):
        shutil.copyfile(experiment(176)/"edge.py", folder/"edge.py")
        shutil.copyfile(experiment(176)/"check.py", folder/"check176.py")
    if number == 185:
        shutil.copyfile(experiment(176)/"search.csv", folder/"search176.csv")
    if number == 187:
        shutil.copyfile(experiment(160)/"masks.csv", folder/"masks.csv")
        shutil.copyfile(experiment(171)/"trials.csv", folder/"trials171.csv")
    if number in (189, 192, 195, 196, 199, 209, 212, 214, 217, 221):
        shutil.copyfile(experiment(183)/"nodes.csv", folder/"nodes.csv")
    if number in (189, 192):
        shutil.copyfile(experiment(183)/"boxes.csv", folder/"boxes.csv")
    if number in (190, 191):
        for table in ("sweep", "controls"):
            shutil.copyfile(experiment(182)/(table+".csv"), folder/(table+"182.csv"))
    if number == 195:
        shutil.copyfile(experiment(156)/"steps.csv", folder/"steps.csv")
        shutil.copyfile(experiment(189)/"stability.csv", folder/"stability.csv")
    if number in (199, 212):
        shutil.copyfile(experiment(189)/"perturb.py", folder/"perturb189.py")
        shutil.copyfile(experiment(189)/"check.py", folder/"check189.py")
    if number == 200:
        shutil.copyfile(experiment(124)/"patches.csv", folder/"patches124.csv")
        for source in (139, 148, 184):
            for table in ("trials", "patches"):
                shutil.copyfile(experiment(source)/(table+".csv"), folder/f"{table}{source}.csv")
        shutil.copyfile(experiment(184)/"contacts.csv", folder/"contacts184.csv")
    if number == 209:
        for name in ("ray.csv", "constants.csv"):
            shutil.copyfile(experiment(196)/name, folder/name)
    if number in (212, 214, 217, 221):
        shutil.copyfile(experiment(196)/"constants.csv", folder/"constants.csv")
    if number in (212, 217, 221):
        shutil.copyfile(experiment(156)/"steps.csv", folder/"steps.csv")
    if number == 212:
        shutil.copyfile(experiment(199)/"imaginary.py", folder/"imaginary199.py")
        shutil.copyfile(experiment(199)/"check.py", folder/"check199.py")
    if number == 213:
        for source, name in ((203, "packet"), (189, "perturb")):
            shutil.copyfile(experiment(source)/f"{name}.py", folder/f"{name}.py")
            shutil.copyfile(experiment(source)/"check.py", folder/f"{name}_check.py")
    if number in (214, 217):
        shutil.copyfile(experiment(199)/"slopes.csv", folder/"slopes.csv")
        shutil.copyfile(experiment(199)/"controls.csv", folder/"tangent_controls.csv")
        name = "bounds.csv" if number == 214 else "curvature_bounds.csv"
        shutil.copyfile(experiment(209)/"bounds.csv", folder/name)
    if number in (217, 221):
        shutil.copyfile(experiment(199)/"quadrature.csv", folder/"quadrature.csv")
    if number == 221:
        shutil.copyfile(experiment(199)/"slopes.csv", folder/"slopes.csv")
        shutil.copyfile(experiment(217)/"cone.csv", folder/"cone.csv")
    if number in (225, 226):
        shutil.copyfile(experiment(221)/"traces.csv", folder/"traces.csv")
        shutil.copyfile(experiment(221)/"bounds.csv", folder/"adjoint.csv")
    if number == 225:
        shutil.copyfile(experiment(199)/"slopes.csv", folder/"slopes.csv")
    if number == 226:
        shutil.copyfile(experiment(225)/"modes.csv", folder/"modes.csv")
    if number in (227, 229):
        shutil.copyfile(experiment(225)/"bounds.csv", folder/"half.csv")
    if number == 230:
        for name in ("limits.csv", "rays.csv"):
            shutil.copyfile(experiment(212)/name, folder/name)
        shutil.copyfile(experiment(221)/"bounds.csv", folder/"adjoint.csv")
        shutil.copyfile(experiment(226)/"controls.csv", folder/"terms.csv")
        shutil.copyfile(experiment(226)/"bands.csv", folder/"bands.csv")
    if number == 232:
        shutil.copyfile(experiment(230)/"bounds.csv", folder/"response.csv")
        shutil.copyfile(experiment(221)/"bounds.csv", folder/"adjoint.csv")
        shutil.copyfile(experiment(226)/"controls.csv", folder/"terms.csv")
        shutil.copyfile(experiment(189)/"shifts.csv", folder/"shifts.csv")
    if number == 236:
        shutil.copyfile(experiment(230)/"bounds.csv", folder/"response.csv")
        shutil.copyfile(experiment(226)/"bands.csv", folder/"bands.csv")
        shutil.copyfile(experiment(226)/"controls.csv", folder/"terms.csv")
        shutil.copyfile(experiment(221)/"bounds.csv", folder/"adjoint.csv")
        shutil.copyfile(experiment(232)/"constants.csv", folder/"scales.csv")
    if number in (237, 238, 243):
        for name in ("readings.csv", "search.csv", "witnesses.csv"):
            shutil.copyfile(experiment(233)/name, folder/name)
    if number in (239, 242, 245, 249):
        shutil.copyfile(experiment(232)/"constants.csv", folder/"scales.csv")
        shutil.copyfile(experiment(236)/"constants.csv", folder/"ordinal.csv")
    if number == 242:
        shutil.copyfile(experiment(230)/"bounds.csv", folder/"response.csv")
    if number == 243:
        shutil.copyfile(experiment(238)/"adaptive.py", folder/"adaptive.py")
    if number == 244:
        for name, suffix in (("branch", ".py"), ("check", ".py"), ("axis", ".csv")):
            shutil.copyfile(experiment(241)/(name+suffix), folder/(name+"241"+suffix))
    if number in (246, 257, 269):
        for source, name in ((156, "persist.py"), (189, "perturb.py")):
            shutil.copyfile(experiment(source)/name, folder/name)
            shutil.copyfile(experiment(source)/"check.py", folder/f"replay{source}.py")
    if number in (248, 253):
        shutil.copyfile(experiment(156)/"persist.py", folder/"persist.py")
        shutil.copyfile(experiment(156)/"check.py", folder/"replay156.py")
        shutil.copyfile(experiment(246)/"bounds.csv", folder/"bounds246.csv")
    if number in (250, 251, 258):
        shutil.copyfile(experiment(156)/"steps.csv", folder/"steps.csv")
        shutil.copyfile(experiment(189)/"tangent.csv", folder/"tangent.csv")
    if number in (251, 258):
        shutil.copyfile(experiment(250)/"steps250.csv", folder/"steps250.csv")
        shutil.copyfile(experiment(250)/"bounds.csv", folder/"scalar.csv")
    if number == 251:
        shutil.copyfile(experiment(221)/"adjoint.py", folder/"adjoint.py")
        shutil.copyfile(experiment(221)/"check.py", folder/"replay221.py")
    if number in (253, 269):
        shutil.copyfile(experiment(248)/"global_turn.py", folder/"global_turn.py")
        shutil.copyfile(experiment(248)/"check.py", folder/"replay248.py")
    if number in (257, 269):
        shutil.copyfile(experiment(246)/"bounds.csv", folder/"bounds246.csv")
    if number == 258:
        shutil.copyfile(experiment(250)/"rayrates.py", folder/"rayrates.py")
        shutil.copyfile(experiment(250)/"check.py", folder/"replay250.py")
        shutil.copyfile(experiment(251)/"traces.csv", folder/"traces.csv")
        shutil.copyfile(experiment(251)/"bounds.csv", folder/"gram.csv")
    if number in (259, 262, 263, 266):
        shutil.copyfile(experiment(258)/"bounds.csv", folder/"amplitude.csv")
    if number == 259:
        shutil.copyfile(experiment(232)/"constants.csv", folder/"scales.csv")
    if number in (259, 262, 263):
        shutil.copyfile(experiment(236)/"constants.csv", folder/"angles.csv")
    if number in (262, 263, 266):
        shutil.copyfile(experiment(251)/"bounds.csv", folder/"gram.csv")
        shutil.copyfile(experiment(259)/"constants.csv", folder/"lattice.csv")
    if number == 266:
        shutil.copyfile(experiment(250)/"bounds.csv", folder/"scalar.csv")
        shutil.copyfile(experiment(251)/"traces.csv", folder/"traces.csv")
    if number == 269:
        shutil.copyfile(experiment(257)/"jets.py", folder/"jets257.py")
        shutil.copyfile(experiment(257)/"bounds.csv", folder/"bounds257.csv")
    if number in (281, 287):
        shutil.copyfile(experiment(59)/"recheck.py", folder/"recheck.py")
    if number == 287:
        shutil.copyfile(experiment(281)/"centre.py", folder/"centre.py")
        shutil.copyfile(experiment(281)/"check.py", folder/"history.py")
    if number == 290:
        for name in ("samples.csv", "events.csv", "fits.csv"):
            shutil.copyfile(experiment(287)/name, folder/name)
    if number == 293:
        for reference in (156, 167):
            for stem in ("steps", "targets"):
                shutil.copyfile(experiment(reference)/f"{stem}.csv", folder/f"{stem}{reference}.csv")
    if number in (299, 312, 316, 320, 323):
        shutil.copyfile(experiment(156)/"steps.csv", folder/"steps156.csv")
        shutil.copyfile(experiment(168)/"propagation.csv", folder/"propagation.csv")
    if number in (306, 309):
        shutil.copyfile(experiment(299)/"rays.csv", folder/"rays.csv")
    if number == 313:
        for name in ("waves.csv", "controls.csv"):
            shutil.copyfile(experiment(307)/name, folder/name)
    if number == 316:
        shutil.copyfile(experiment(156)/"persist.py", folder/"persist.py")
        shutil.copyfile(experiment(156)/"check.py", folder/"replay156.py")
    if number in (319, 322, 325):
        shutil.copyfile(experiment(315)/"bracket.csv", folder/"bracket.csv")
    if number in (320, 326):
        shutil.copyfile(experiment(312)/"arcs.csv", folder/"arcs312.csv")
    if number in (320, 323):
        for stem in ("steps", "capture"):
            shutil.copyfile(experiment(316)/(stem+".csv"), folder/(stem+"316.csv"))
    if number == 323:
        shutil.copyfile(experiment(320)/"roots.csv", folder/"roots320.csv")
        shutil.copyfile(experiment(320)/"moving.py", folder/"moving320.py")
        shutil.copyfile(experiment(320)/"check.py", folder/"replay320.py")
    if number == 326:
        shutil.copyfile(experiment(316)/"capture.csv", folder/"capture316.csv")
        shutil.copyfile(experiment(323)/"thresholds.csv", folder/"thresholds323.csv")
    if number in (349, 351):
        shutil.copyfile(experiment(160)/"masks.csv", folder/"masks.csv")
    if number in (351, 381):
        for name in ("solver.hpp", "diamonds.py"):
            shutil.copyfile(experiment(349)/name, folder/name)
    if number == 381:
        for source, alias in (("trial.cpp", "trial351.cpp"), ("certify.cpp", "certify351.cpp"),
                              ("pulses.py", "pulses351.py"), ("check.py", "audit351.py")):
            shutil.copyfile(experiment(351)/source, folder/alias)
        shutil.copyfile(experiment(378)/"masks.csv", folder/"masks378.csv")
    if number == 399:
        for name in ("series.py", "steps.csv", "endpoint.csv"):
            shutil.copyfile(experiment(395)/name, folder/name)
    if number == 405:
        for study, name in ((395, "series.py"), (395, "oneleft.py"),
                            (399, "singlezero.py"), (402, "handoff.csv")):
            shutil.copyfile(experiment(study)/name, folder/name)
        for study in (395, 399):
            shutil.copyfile(experiment(study)/"check.py", folder/f"audit{study}.py")
    if number == 408:
        shutil.copyfile(experiment(405)/"errors.csv", folder/"errors.csv")
    if number == 417:
        shutil.copyfile(experiment(402)/"branch.py", folder/"branch.py")
        shutil.copyfile(experiment(402)/"check.py", folder/"check402.py")
    if number == 419:
        for study, name in ((395, "series.py"), (395, "oneleft.py"),
                            (399, "singlezero.py"), (405, "slip.py"), (417, "handoff.csv")):
            shutil.copyfile(experiment(study)/name, folder/name)
        for study in (395, 399, 405):
            shutil.copyfile(experiment(study)/"check.py", folder/f"audit{study}.py")
    if number == 420:
        shutil.copyfile(experiment(414)/"rates.csv", folder/"rates.csv")
    if number == 422:
        shutil.copyfile(experiment(420)/"ratios.csv", folder/"ratios.csv")
    if number in (427, 429, 440):
        for name in ("branch.py", "modes.csv"):
            shutil.copyfile(experiment(402)/name, folder/name)
    if number in (429, 440):
        shutil.copyfile(experiment(427)/"shared.csv", folder/"shared.csv")
    if number in (430, 443):
        for name in ("series.py", "oneleft.py"):
            shutil.copyfile(experiment(395)/name, folder/name)
        shutil.copyfile(experiment(395)/"check.py", folder/"check395.py")
    if number == 430:
        shutil.copyfile(experiment(429)/"handoff.csv", folder/"handoff.csv")
    if number in (437, 446):
        shutil.copyfile(experiment(427)/"coefficients.csv", folder/"coefficients.csv")
    if number == 440:
        shutil.copyfile(experiment(429)/"weights.py", folder/"weights.py")
        shutil.copyfile(experiment(429)/"check.py", folder/"check429.py")
    if number == 443:
        shutil.copyfile(experiment(430)/"bracket.py", folder/"bracket.py")
        shutil.copyfile(experiment(430)/"check.py", folder/"check430.py")
    if number in (443, 449):
        shutil.copyfile(experiment(440)/"handoff.csv", folder/"handoff.csv")
    if number in (446, 449):
        shutil.copyfile(experiment(443)/"steps.csv", folder/"steps.csv")
    if number == 447:
        shutil.copyfile(experiment(444)/"sines.py", folder/"sines.py")
        shutil.copyfile(experiment(444)/"check.py", folder/"check444.py")
    if number == 449:
        shutil.copyfile(experiment(395)/"series.py", folder/"series.py")
        shutil.copyfile(experiment(399)/"singlezero.py", folder/"singlezero.py")
        shutil.copyfile(experiment(399)/"check.py", folder/"check399.py")
    if number in (497, 501):
        shutil.copyfile(experiment(493)/"witness.py", folder/"source493.py")
        shutil.copyfile(experiment(493)/"check.py", folder/"replay493.py")
    if number == 504:
        shutil.copyfile(experiment(499)/"array.py", folder/"source499.py")
        shutil.copyfile(experiment(499)/"check.py", folder/"replay499.py")
    if number == 508:
        shutil.copyfile(experiment(500)/"placement.py", folder/"source500.py")
        shutil.copyfile(experiment(500)/"check.py", folder/"replay500.py")
    if number in (513, 528):
        shutil.copyfile(experiment(505)/"overlap.py", folder/"source505.py")
        shutil.copyfile(experiment(505)/"check.py", folder/"replay505.py")
    if number == 532:
        shutil.copyfile(experiment(529)/"false.py", folder/"source529.py")
        shutil.copyfile(experiment(529)/"check.py", folder/"replay529.py")
    if number == 536:
        shutil.copyfile(experiment(533)/"swings.py", folder/"source533.py")
        shutil.copyfile(experiment(533)/"check.py", folder/"replay533.py")
    if number in (537, 542):
        shutil.copyfile(experiment(531)/"pilot.py", folder/"source531.py")
        shutil.copyfile(experiment(531)/"check.py", folder/"replay531.py")
    if number == 542:
        shutil.copyfile(experiment(537)/"choice.py", folder/"source537.py")
        shutil.copyfile(experiment(537)/"check.py", folder/"replay537.py")
    if number == 543:
        shutil.copyfile(experiment(539)/"adjacent.py", folder/"source539.py")
        shutil.copyfile(experiment(539)/"check.py", folder/"replay539.py")
    if number == 547:
        shutil.copyfile(experiment(544)/"tests.csv", folder/"544-tests.csv")
        shutil.copyfile(experiment(545)/"controls.csv", folder/"545-controls.csv")
    if number == 553:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
    if number == 554:
        shutil.copyfile(experiment(539)/"adjacent.py", folder/"source539.py")
        shutil.copyfile(experiment(539)/"check.py", folder/"replay539.py")
    if number == 556:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
    if number == 557:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(553)/"coherent.py", folder/"source553.py")
        shutil.copyfile(experiment(553)/"check.py", folder/"replay553.py")
        shutil.copyfile(experiment(553)/"tests.csv", folder/"553-tests.csv")
    if number == 558:
        shutil.copyfile(experiment(554)/"precision.py", folder/"source554.py")
        shutil.copyfile(experiment(554)/"check.py", folder/"replay554.py")
    if number == 560:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
    if number == 562:
        shutil.copyfile(experiment(539)/"adjacent.py", folder/"source539.py")
        shutil.copyfile(experiment(539)/"check.py", folder/"replay539.py")
    if number == 564:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
    if number == 565:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
    if number == 566:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
    if number == 567:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
    if number == 568:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
    if number == 569:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
    if number == 570:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
    if number == 571:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(568)/"shared.py", folder/"source568.py")
        shutil.copyfile(experiment(568)/"check.py", folder/"replay568.py")
    if number == 572:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(570)/"corridor.py", folder/"source570.py")
        shutil.copyfile(experiment(570)/"check.py", folder/"replay570.py")
    if number == 573:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
    if number == 574:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(568)/"shared.py", folder/"source568.py")
        shutil.copyfile(experiment(568)/"check.py", folder/"replay568.py")
        shutil.copyfile(experiment(571)/"joint.py", folder/"source571.py")
        shutil.copyfile(experiment(571)/"check.py", folder/"replay571.py")
    if number == 575:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(569)/"certificate.py", folder/"source569.py")
    if number == 576:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(567)/"relay.py", folder/"source567.py")
        shutil.copyfile(experiment(567)/"check.py", folder/"replay567.py")
        shutil.copyfile(experiment(574)/"tests.csv", folder/"574-tests.csv")
    if number == 577:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(570)/"corridor.py", folder/"source570.py")
        shutil.copyfile(experiment(570)/"check.py", folder/"replay570.py")
    if number == 578:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(568)/"check.py", folder/"replay568.py")
        shutil.copyfile(experiment(568)/"tests.csv", folder/"shared568.csv")
        shutil.copyfile(experiment(569)/"certificate.py", folder/"source569.py")
    if number == 579:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(569)/"certificate.py", folder/"source569.py")
        shutil.copyfile(experiment(573)/"tests.csv", folder/"measure573.csv")
    if number == 580:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(573)/"centroid.py", folder/"source573.py")
        shutil.copyfile(experiment(573)/"check.py", folder/"replay573.py")
    if number == 581:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(567)/"relay.py", folder/"source567.py")
        shutil.copyfile(experiment(567)/"check.py", folder/"replay567.py")
        shutil.copyfile(experiment(574)/"tests.csv", folder/"574-tests.csv")
        shutil.copyfile(experiment(576)/"receiver.py", folder/"source576.py")
        shutil.copyfile(experiment(576)/"check.py", folder/"replay576.py")
    if number == 582:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(569)/"certificate.py", folder/"source569.py")
        shutil.copyfile(experiment(575)/"enclosure.py", folder/"source575.py")
        shutil.copyfile(experiment(575)/"check.py", folder/"replay575.py")
    if number == 583:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(573)/"centroid.py", folder/"source573.py")
        shutil.copyfile(experiment(573)/"check.py", folder/"replay573.py")
    if number == 584:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(567)/"relay.py", folder/"source567.py")
        shutil.copyfile(experiment(567)/"check.py", folder/"replay567.py")
        shutil.copyfile(experiment(574)/"tests.csv", folder/"574-tests.csv")
        shutil.copyfile(experiment(576)/"receiver.py", folder/"source576.py")
        shutil.copyfile(experiment(576)/"check.py", folder/"replay576.py")
        shutil.copyfile(experiment(581)/"output.py", folder/"source581.py")
        shutil.copyfile(experiment(581)/"check.py", folder/"replay581.py")
    if number == 585:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(569)/"certificate.py", folder/"source569.py")
        shutil.copyfile(experiment(575)/"enclosure.py", folder/"source575.py")
        shutil.copyfile(experiment(575)/"check.py", folder/"replay575.py")
        shutil.copyfile(experiment(582)/"quartic.py", folder/"source582.py")
        # The staged replay of 582 loads its driver by the original name.
        shutil.copyfile(experiment(582)/"quartic.py", folder/"quartic.py")
        shutil.copyfile(experiment(582)/"check.py", folder/"replay582.py")
    if number == 586:
        shutil.copyfile(experiment(585)/"controls.csv", folder/"limits585.csv")
    if number == 587:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(570)/"corridor.py", folder/"source570.py")
        shutil.copyfile(experiment(570)/"check.py", folder/"replay570.py")
    if number == 589:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(566)/"invariants.py", folder/"source566.py")
        shutil.copyfile(experiment(566)/"check.py", folder/"replay566.py")
        shutil.copyfile(experiment(569)/"certificate.py", folder/"source569.py")
        shutil.copyfile(experiment(575)/"enclosure.py", folder/"source575.py")
        shutil.copyfile(experiment(575)/"check.py", folder/"replay575.py")
        shutil.copyfile(experiment(582)/"quartic.py", folder/"source582.py")
        shutil.copyfile(experiment(582)/"check.py", folder/"replay582.py")
        shutil.copyfile(experiment(582)/"quartic.py", folder/"quartic.py")
        shutil.copyfile(experiment(585)/"controls.csv", folder/"limits585.csv")
        shutil.copyfile(experiment(585)/"reversal.py", folder/"source585.py")
        shutil.copyfile(experiment(585)/"reversal.py", folder/"reversal.py")
        shutil.copyfile(experiment(585)/"check.py", folder/"replay585.py")
    if number == 590:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(570)/"corridor.py", folder/"source570.py")
        shutil.copyfile(experiment(570)/"check.py", folder/"replay570.py")
        shutil.copyfile(experiment(587)/"cascade.py", folder/"source587.py")
        shutil.copyfile(experiment(587)/"check.py", folder/"replay587.py")
    if number == 593:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(570)/"corridor.py", folder/"source570.py")
        shutil.copyfile(experiment(570)/"check.py", folder/"replay570.py")
        shutil.copyfile(experiment(587)/"cascade.py", folder/"source587.py")
        shutil.copyfile(experiment(587)/"check.py", folder/"replay587.py")
        shutil.copyfile(experiment(587)/"controls.csv", folder/"587-controls.csv")
    if number == 594:
        shutil.copyfile(experiment(585)/"controls.csv", folder/"limits585.csv")
        shutil.copyfile(experiment(589)/"tests.csv", folder/"tests589.csv")
    if number == 598:
        shutil.copyfile(experiment(551)/"packets.py", folder/"source551.py")
        shutil.copyfile(experiment(551)/"check.py", folder/"replay551.py")
        shutil.copyfile(experiment(556)/"check.py", folder/"replay556.py")
        shutil.copyfile(experiment(565)/"release.py", folder/"source565.py")
        shutil.copyfile(experiment(565)/"check.py", folder/"replay565.py")
        shutil.copyfile(experiment(570)/"corridor.py", folder/"source570.py")
        shutil.copyfile(experiment(570)/"check.py", folder/"replay570.py")
        shutil.copyfile(experiment(587)/"cascade.py", folder/"source587.py")
        shutil.copyfile(experiment(587)/"check.py", folder/"replay587.py")
        shutil.copyfile(experiment(590)/"echo.py", folder/"source590.py")
        shutil.copyfile(experiment(590)/"check.py", folder/"replay590.py")
    if number == 603:
        shutil.copyfile(experiment(601)/"scatter.py", folder/"source601.py")
        shutil.copyfile(experiment(601)/"check.py", folder/"replay601.py")
        shutil.copyfile(experiment(601)/"controls.csv", folder/"601-controls.csv")
    if number == 605:
        shutil.copyfile(experiment(600)/"tests.csv", folder/"peaks600.csv")
    if number == 612:
        shutil.copyfile(experiment(607)/"pattern.py", folder/"source607.py")
    if number == 616:
        shutil.copyfile(experiment(614)/"tests.csv", folder/"tests614.csv")
    if number == 618:
        shutil.copyfile(experiment(615)/"tuning.py", folder/"tuning615.py")
        shutil.copyfile(experiment(615)/"check.py", folder/"check615.py")
    if number in (622, 625, 626, 633):
        shutil.copyfile(experiment(600)/"beats.py", folder/"beats600.py")
        shutil.copyfile(experiment(600)/"check.py", folder/"check600.py")
    if number in (622, 626):
        shutil.copyfile(experiment(600)/"tests.csv", folder/"tests600.csv")
    if number in (625, 626, 633):
        shutil.copyfile(experiment(622)/"calibration.py", folder/"calibration622.py")
        shutil.copyfile(experiment(622)/"check.py", folder/"check622.py")
    if number == 628:
        shutil.copyfile(experiment(623)/"observer.py", folder/"source623.py")
        shutil.copyfile(experiment(623)/"check.py", folder/"replay623.py")
    if number in (635, 636):
        shutil.copyfile(experiment(632)/"contrast.py", folder/"source632.py")
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number == 637:
        shutil.copyfile(experiment(632)/"tests.csv", folder/"tests632.csv")
        shutil.copyfile(experiment(632)/"controls.csv", folder/"controls632.csv")
        shutil.copyfile(experiment(635)/"tests.csv", folder/"tests635.csv")
        shutil.copyfile(experiment(636)/"tests.csv", folder/"tests636.csv")
        shutil.copyfile(experiment(636)/"controls.csv", folder/"controls636.csv")
    if number == 638:
        shutil.copyfile(experiment(632)/"contrast.py", folder/"source632.py")
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number == 639:
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number == 640:
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
        shutil.copyfile(experiment(639)/"copy.py", folder/"source639.py")
        shutil.copyfile(experiment(639)/"check.py", folder/"replay639.py")
    if number == 642:
        shutil.copyfile(experiment(632)/"contrast.py", folder/"source632.py")
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number == 643:
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number == 644:
        shutil.copyfile(experiment(632)/"contrast.py", folder/"source632.py")
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number == 646:
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
        shutil.copyfile(experiment(639)/"copy.py", folder/"source639.py")
        shutil.copyfile(experiment(639)/"check.py", folder/"replay639.py")
    if number == 647:
        shutil.copyfile(experiment(632)/"contrast.py", folder/"source632.py")
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number in (649, 651, 652, 654, 657):
        shutil.copyfile(experiment(632)/"contrast.py", folder/"source632.py")
        shutil.copyfile(experiment(632)/"check.py", folder/"replay632.py")
    if number in (668, 671, 672):
        shutil.copyfile(experiment(654)/"tests.csv", folder/"pointer_table.csv")
        shutil.copyfile(experiment(659)/"tests.csv", folder/"enclosure_table.csv")
    print(f"Running in {folder}",flush=True)
    for script in scripts[number]:
        subprocess.run([sys.executable, "-B", script], cwd=folder, check=True)
    print(f"Results saved in {folder}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment",type=int,choices=range(1,678))
    run(parser.parse_args().experiment)
