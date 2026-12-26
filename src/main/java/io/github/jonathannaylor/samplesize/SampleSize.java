package io.github.jonathannaylor.samplesize;

/**
 * Works out how many participants a study needs.
 *
 * <p>Proportions, confidence levels, significance levels and power are numbers between 0 and 1, so
 * 95% is written {@code 0.95}. Tests are two-sided, groups are equal in size, and every result is
 * rounded up to a whole number of people. All methods assume simple random sampling.
 *
 * <pre>{@code
 * SampleSize.forProportion(0.95, 0.05, 0.5);        // 385
 * SampleSize.forProportion(0.95, 0.05, 0.5, 1000);  // 278
 * SampleSize.perGroupForMeans(0.05, 0.80, 0.5);     // 64
 * }</pre>
 *
 * <p>Methods throw {@link IllegalArgumentException} when an argument is out of range.
 */
public final class SampleSize {
  private static final double LIMIT = 1e15;

  private SampleSize() {}

  /**
   * Participants needed to estimate a proportion, using Cochran's formula.
   *
   * @param confidence confidence level, such as 0.95
   * @param margin margin of error, such as 0.05
   * @param proportion expected proportion; use 0.5 if you have no idea, which gives the largest sample
   * @return number of participants
   */
  public static long forProportion(double confidence, double margin, double proportion) {
    return roundUp(proportion(confidence, margin, proportion));
  }

  /**
   * Participants needed to estimate a proportion in a population of known size.
   *
   * @param confidence confidence level, such as 0.95
   * @param margin margin of error, such as 0.05
   * @param proportion expected proportion
   * @param population number of people in the population
   * @return number of participants, never more than the population
   */
  public static long forProportion(
      double confidence, double margin, double proportion, long population) {
    return finite(proportion(confidence, margin, proportion), population);
  }

  /**
   * Participants needed to estimate a mean. The margin and the standard deviation must be in the
   * same unit.
   *
   * @param confidence confidence level, such as 0.95
   * @param margin margin of error
   * @param standardDeviation expected standard deviation
   * @return number of participants
   */
  public static long forMean(double confidence, double margin, double standardDeviation) {
    return roundUp(mean(confidence, margin, standardDeviation));
  }

  /**
   * Participants needed to estimate a mean in a population of known size.
   *
   * @param confidence confidence level, such as 0.95
   * @param margin margin of error
   * @param standardDeviation expected standard deviation
   * @param population number of people in the population
   * @return number of participants, never more than the population
   */
  public static long forMean(
      double confidence, double margin, double standardDeviation, long population) {
    return finite(mean(confidence, margin, standardDeviation), population);
  }

  /**
   * Participants <strong>in each group</strong> for an independent samples t test.
   *
   * <p>This is the normal formula with Guenther's correction for the t distribution. In 45 common
   * settings it matched the exact calculation 43 times and was one participant per group too low
   * twice.
   *
   * @param alpha significance level, such as 0.05
   * @param power power, such as 0.80
   * @param cohensD difference between the means divided by the standard deviation; the sign does not
   *     matter
   * @return number of participants in each group
   */
  public static long perGroupForMeans(double alpha, double power, double cohensD) {
    double z = quantiles(alpha, power);
    double d = effect(cohensD);
    double za = twoSided(alpha);
    return roundUp(2 * square(z / d) + za * za / 4);
  }

  /**
   * Participants <strong>in each group</strong> for comparing two independent proportions, without
   * continuity correction.
   *
   * @param alpha significance level, such as 0.05
   * @param power power, such as 0.80
   * @param first expected proportion in the first group
   * @param second expected proportion in the second group
   * @return number of participants in each group
   */
  public static long perGroupForProportions(
      double alpha, double power, double first, double second) {
    quantiles(alpha, power);
    fraction("first", first);
    fraction("second", second);
    double difference = effect(first - second);
    double pooled = (first + second) / 2;
    double a = twoSided(alpha) * Math.sqrt(2 * pooled * (1 - pooled));
    double b =
        normalQuantile(power) * Math.sqrt(first * (1 - first) + second * (1 - second));
    return roundUp(square((a + b) / difference));
  }

  /**
   * Participants needed to detect a correlation, using Fisher's z transformation.
   *
   * @param alpha significance level, such as 0.05
   * @param power power, such as 0.80
   * @param correlation expected correlation; the sign does not matter
   * @return number of participants
   */
  public static long forCorrelation(double alpha, double power, double correlation) {
    double z = quantiles(alpha, power);
    double r = effect(correlation);
    fraction("correlation", r);
    return roundUp(square(z / (0.5 * Math.log((1 + r) / (1 - r)))) + 3);
  }

  /**
   * People to recruit so that enough remain after some drop out.
   *
   * @param participants participants needed at the end
   * @param dropoutRate share expected to drop out, from 0 up to but not including 1
   * @return number of people to recruit
   */
  public static long allowForDropout(long participants, double dropoutRate) {
    if (participants <= 0) {
      throw new IllegalArgumentException("participants must be greater than 0");
    }
    if (dropoutRate == 0) {
      return participants;
    }
    fraction("dropoutRate", dropoutRate);
    return roundUp(participants / (1 - dropoutRate));
  }

  private static double proportion(double confidence, double margin, double p) {
    fraction("confidence", confidence);
    fraction("margin", margin);
    fraction("proportion", p);
    double z = twoSided(1 - confidence);
    return z * z * p * (1 - p) / (margin * margin);
  }

  private static double mean(double confidence, double margin, double sd) {
    fraction("confidence", confidence);
    positive("margin", margin);
    positive("standardDeviation", sd);
    return square(twoSided(1 - confidence) * sd / margin);
  }

  private static long finite(double n, long population) {
    if (population <= 0) {
      throw new IllegalArgumentException("population must be greater than 0");
    }
    return Math.min(population, roundUp(n / (1 + (n - 1) / population)));
  }

  private static double quantiles(double alpha, double power) {
    fraction("alpha", alpha);
    fraction("power", power);
    if (power <= alpha) {
      throw new IllegalArgumentException("power must be greater than alpha");
    }
    return twoSided(alpha) + normalQuantile(power);
  }

  private static double effect(double value) {
    if (value == 0) {
      throw new IllegalArgumentException("there is no difference to detect");
    }
    double size = Math.abs(value);
    positive("effect size", size);
    return size;
  }

  private static void fraction(String name, double value) {
    if (!(value > 0 && value < 1)) {
      throw new IllegalArgumentException(name + " must be between 0 and 1, but was " + value);
    }
  }

  private static void positive(String name, double value) {
    if (!(value > 0) || Double.isInfinite(value)) {
      throw new IllegalArgumentException(name + " must be greater than 0, but was " + value);
    }
  }

  /** Rounds up, ignoring the tiny excess that floating point can leave behind. */
  private static long roundUp(double value) {
    if (!(value <= LIMIT)) {
      throw new IllegalArgumentException("the sample would be too large to be useful");
    }
    return Math.max(1, (long) Math.ceil(value * (1 - 1e-12)));
  }

  private static double square(double value) {
    return value * value;
  }

  private static double twoSided(double alpha) {
    return -normalQuantile(alpha / 2);
  }

  /** Quantile of the standard normal distribution: Wichura's algorithm AS 241. */
  static double normalQuantile(double p) {
    double q = p - 0.5;
    if (Math.abs(q) <= 0.425) {
      double r = 0.180625 - q * q;
      return q * ratio(CENTRE_A, CENTRE_B, r);
    }
    double s = Math.sqrt(-Math.log(q < 0 ? p : 1 - p));
    double tail = s <= 5 ? ratio(MIDDLE_A, MIDDLE_B, s - 1.6) : ratio(FAR_A, FAR_B, s - 5);
    return q < 0 ? -tail : tail;
  }

  private static double ratio(double[] a, double[] b, double x) {
    return poly(a, x) / poly(b, x);
  }

  private static double poly(double[] c, double x) {
    double sum = 0;
    for (int i = c.length - 1; i >= 0; i--) {
      sum = sum * x + c[i];
    }
    return sum;
  }

  private static final double[] CENTRE_A = {
    3.3871328727963666080, 1.3314166789178437745e2, 1.9715909503065514427e3,
    1.3731693765509461125e4, 4.5921953931549871457e4, 6.7265770927008700853e4,
    3.3430575583588128105e4, 2.5090809287301226727e3
  };
  private static final double[] CENTRE_B = {
    1, 4.2313330701600911252e1, 6.8718700749205790830e2,
    5.3941960214247511077e3, 2.1213794301586595867e4, 3.9307895800092710610e4,
    2.8729085735721942674e4, 5.2264952788528545610e3
  };
  private static final double[] MIDDLE_A = {
    1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
    3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
    2.27238449892691845833e-2, 7.74545014278341407640e-4
  };
  private static final double[] MIDDLE_B = {
    1, 2.05319162663775882187, 1.67638483018380384940,
    6.89767334985100004550e-1, 1.48103976427480074590e-1, 1.51986665636164571966e-2,
    5.47593808499534494600e-4, 1.05075007164441684324e-9
  };
  private static final double[] FAR_A = {
    6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
    2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
    2.71155556874348757815e-5, 2.01033439929228813265e-7
  };
  private static final double[] FAR_B = {
    1, 5.99832206555887937690e-1, 1.36929880922735805310e-1,
    1.48753612908506148525e-2, 7.86869131145613259100e-4, 1.84631831751005468180e-5,
    1.42151175831644588870e-7, 2.04426310338993978564e-15
  };
}
